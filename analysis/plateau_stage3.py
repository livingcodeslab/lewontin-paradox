#!/usr/bin/env python3
"""Stage 3: deterministic cap quantiles, k profiles, bootstrap uncertainty and
two-by-two extrapolation perturbations for the Stage 2 joint model.

The deterministic component CDF conditions on Z_p, the shared factor in the
logit p marginal.  Conditional on Z_p=z, p is fixed and Z_T is normal with
mean rho z and standard deviation sqrt(1-rho^2), so the component event is a
single normal-tail probability.  Two deterministic quadrature rules are used:

* for k < 100, Gauss-Hermite quadrature in Z_p;
* for k >= 100, a transition-centred composite Gauss-Legendre rule in Z_p with
  analytic normal tails (the conditional probability can become a narrow step
  when Y is strongly capped).

Total quantiles are analytic because T=Y/(1+kY) is monotone in Y.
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
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_joint as s2
import plateau_target as s1
import deterministic_quad as dq

OUT = ROOT / "analysis" / "plateau_stage3"
OUT.mkdir(parents=True, exist_ok=True)
STAGE1 = ROOT / "analysis" / "plateau_target"
STAGE2 = ROOT / "analysis" / "plateau_joint"

QTAIL = np.array([0.90, 0.95])
LOSS_QS = np.asarray(s1.QUANTILES, dtype=float)
K_GRID = np.array([0.0, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0,
                   5.0, 10.0, 20.0, 100.0, 1000.0, 10000.0])
BOOT_K_GRID = K_GRID.copy()
EXTRAP_PERTURBATIONS = ["continue_continue", "hold_T", "hold_p", "hold_both", "unchanged"]
EXTRAP_REGIONS = ["all", "in_support", "extrapolating", "nc_ge_1e7"]
BISECT_ITERS = 26
PROD_GH_ORDER = 48
PROD_CHECK_ORDER = 80
PROD_ROBUST_ORDER = 8
REF_GH_ORDER = 80
REF_CHECK_ORDER = 128
REF_ROBUST_ORDER = 16
GH_TOL = 1e-7
NEAR_TOL = 0.01
NUM_TOL = 5e-4
BOOT_B = 40
BOOT_SEED = 20261231
BOOT_FITS = [
    ("legacy_primary", "full_sample", "full"),
    ("legacy_primary", "census_holdout", "nc_ge_1e7"),
    ("current_paf_matched", "full_sample", "full"),
    ("current_paf_matched", "census_holdout", "nc_ge_1e7"),
]
VALIDATION_FITS = [
    ("legacy_primary", "full_sample", "full"),
    ("current_paf_matched", "full_sample", "full"),
    ("current_paf_matched", "source_holdout", "Greenspoon models"),
    ("legacy_primary", "census_holdout", "nc_ge_1e7"),
]
CONVERGENCE_K = (0.0, 50.0, 100.0, 1000.0, 10000.0)


def params_from_fit(row) -> dict:
    return {
        "params_T": [float(row.a_T), float(row.b_T), float(row.c_T), float(row.d_T)],
        "params_p": [float(row.a_p), float(row.b_p), float(row.c_p), float(row.d_p)],
        "rho": float(row.rho),
    }


def mu_sig(x: np.ndarray, params):
    a, b, c, d = [float(v) for v in params]
    return a + b * x, np.exp(c + d * x)


def total_quantiles(muT, sigT, k: float, qs: np.ndarray):
    qs = np.asarray(qs, dtype=float)
    Yq = 10.0 ** (muT[:, None] + sigT[:, None] * norm.ppf(qs)[None, :])
    return Yq / (1.0 + float(k) * Yq)


def component_cdf(c: np.ndarray, muT, sigT, muP, sigP, rho: float,
                  component: str, k: float, reference: bool = False) -> np.ndarray:
    c = np.asarray(c, dtype=float)
    if c.ndim == 1:
        c = c[:, None]
    if reference:
        return dq.cdf_hybrid(c, muT, sigT, muP, sigP, rho, component, float(k),
                             gh_order=REF_GH_ORDER, gh_check_order=REF_CHECK_ORDER,
                             gh_tol=1e-10, robust_order=REF_ROBUST_ORDER)
    return dq.cdf_hybrid(c, muT, sigT, muP, sigP, rho, component, float(k),
                         gh_order=PROD_GH_ORDER, gh_check_order=PROD_CHECK_ORDER,
                         gh_tol=GH_TOL, robust_order=PROD_ROBUST_ORDER)


def component_quantiles(muT, sigT, muP, sigP, rho: float, k: float,
                        qs: np.ndarray = QTAIL, component: str = "pi_ch",
                        reference: bool = False):
    qs = np.asarray(qs, dtype=float)
    hi = total_quantiles(muT, sigT, k, qs) * (1.0 + 1e-12)
    lo = np.zeros_like(hi)
    for _ in range(BISECT_ITERS):
        mid = 0.5 * (lo + hi)
        F = component_cdf(mid, muT, sigT, muP, sigP, rho, component, k,
                          reference=reference)
        lo = np.where(F < qs[None, :], mid, lo)
        hi = np.where(F >= qs[None, :], mid, hi)
    return hi


def deterministic_quantiles(muT, sigT, muP, sigP, rho: float, k: float,
                            qs: np.ndarray = QTAIL, reference: bool = False):
    qs = np.asarray(qs, dtype=float)
    out = {"pi_total": total_quantiles(muT, sigT, k, qs)}
    out["pi_ch"] = component_quantiles(muT, sigT, muP, sigP, rho, k, qs, "pi_ch",
                                       reference=reference)
    out["pi_co"] = component_quantiles(muT, sigT, muP, sigP, rho, k, qs, "pi_co",
                                       reference=reference)
    return out


def deterministic_loss(df: pd.DataFrame, model: dict, k: float,
                       qs: np.ndarray = LOSS_QS, reference: bool = False) -> dict:
    x = np.log10(df.nc.to_numpy(dtype=float)) - 7.0
    muT, sigT = mu_sig(x, model["params_T"])
    muP, sigP = mu_sig(x, model["params_p"])
    q = deterministic_quantiles(muT, sigT, muP, sigP, model["rho"], k, qs,
                                reference=reference)
    comps = {}
    for comp in s1.COMPONENTS:
        y = df[comp].to_numpy(dtype=float)
        comps[comp] = float(s1.pinball_loss(y, q[comp], qs))
    return dict(loss=float(np.mean([comps[c] for c in s1.COMPONENTS])),
                pi_total=comps["pi_total"], pi_ch=comps["pi_ch"],
                pi_co=comps["pi_co"])


N_WORKERS = min(16, os.cpu_count() or 1)


def _profile_task(task):
    mask, split, group, fit_dict, train = task
    model = params_from_fit(pd.Series(fit_dict))
    losses = []
    for k in K_GRID:
        loss = deterministic_loss(train, model, float(k), LOSS_QS)
        losses.append((float(k), loss))
    min_loss = min(v["loss"] for _, v in losses)
    near = [k for k, v in losses if (v["loss"] - min_loss) <= NEAR_TOL * min_loss]
    rows = []
    for k, v in losses:
        rows.append(dict(
            mask=mask, split=split, heldout_group=group, n=len(train),
            k=float(k), A=(float("inf") if k == 0 else float(1.0 / k)),
            loss=v["loss"], pi_total_loss=v["pi_total"],
            pi_ch_loss=v["pi_ch"], pi_co_loss=v["pi_co"],
            min_loss=min_loss, delta_loss=v["loss"] - min_loss,
            within_near=(float(k) in near),
        ))
    return rows


def _boot_task(task):
    mask, split, group, b, train, idx = task
    sample = train.iloc[np.asarray(idx)].copy()
    sample["nc"] = sample["nc"].to_numpy(dtype=float)
    model = s2.fit_joint(sample)
    losses = []
    for k in BOOT_K_GRID:
        L = deterministic_loss(sample, model, float(k), LOSS_QS)["loss"]
        losses.append((float(k), L))
    best_k, best_loss = min(losses, key=lambda kv: kv[1])
    near = [k for k, L in losses if L - best_loss <= NEAR_TOL * best_loss]
    return [dict(mask=mask, split=split, heldout_group=group,
                 bootstrap=int(b), best_k=float(best_k),
                 best_A=(float("inf") if best_k == 0 else float(1.0 / best_k)),
                 best_loss=float(best_loss),
                 near_k_min=float(min(near)), near_k_max=float(max(near)),
                 k0_within_near=bool(0.0 in near))]


def _conv_task(task):
    mask, split, group, fit_dict, train, k = task
    model = params_from_fit(pd.Series(fit_dict))
    x = np.log10(train.nc.to_numpy(dtype=float)) - 7.0
    muT, sigT = mu_sig(x, model["params_T"])
    muP, sigP = mu_sig(x, model["params_p"])
    ref = deterministic_quantiles(muT, sigT, muP, sigP, model["rho"],
                                  float(k), LOSS_QS, reference=True)
    pred = deterministic_quantiles(muT, sigT, muP, sigP, model["rho"],
                                   float(k), LOSS_QS, reference=False)
    rows = []
    for comp in s1.COMPONENTS:
        rel = np.max(np.abs(pred[comp] - ref[comp]) /
                     np.maximum(ref[comp], 1e-30))
        rows.append(dict(mask=mask, split=split, heldout_group=group,
                         k=float(k), component=comp, max_rel_diff=float(rel),
                         production=True))
    return rows


def _seed_fit_task(task):
    mask, split, group, fit_dict, train, seed_rows = task
    model = params_from_fit(pd.Series(fit_dict))
    base = deterministic_loss(train, model, 0.0, LOSS_QS)["loss"]
    rows = []
    for sr in seed_rows:
        A = float(sr["A_hat"])
        k = 0.0 if not np.isfinite(A) else 1.0 / A
        loss = deterministic_loss(train, model, k, LOSS_QS)["loss"]
        det_rel = float((loss - base) / base)
        sim_rel = float((float(sr["cap_train_loss"]) - float(sr["base_train_loss"])) /
                        float(sr["base_train_loss"]))
        rows.append(dict(
            mask=mask, split=split, heldout_group=group, seed=int(sr["seed"]),
            A_hat=A, k=k, deterministic_loss=float(loss),
            deterministic_base_loss=float(base),
            deterministic_relative_change=det_rel,
            simulation_relative_change=sim_rel,
            simulation_improves=bool(sim_rel < -1e-15),
            deterministic_improves=bool(det_rel < -1e-15),
            direction_reversal=bool((sim_rel < -1e-15 and det_rel >= -1e-15) or
                                    (sim_rel > 1e-15 and det_rel <= 1e-15)),
        ))
    return rows


def get_mask_df(mask: str, g_legacy: pd.DataFrame, g_current: pd.DataFrame):
    return g_legacy if mask == "legacy_primary" else g_current


def get_train_df(mask: str, split: str, group: str, g_legacy, g_current):
    df = get_mask_df(mask, g_legacy, g_current)
    if split == "full_sample":
        return df
    train, _ = s2.select_test_train(df, split, group)
    return train


def write_design():
    design = {
        "stage": "dialectic-2026-12-26-stage-3",
        "inputs": {
            "stage1_frozen_design": "analysis/plateau_target/frozen_design.json",
            "stage2_design": "analysis/plateau_joint/stage2_design.json",
            "stage2_fits": "analysis/plateau_joint/joint_model_fits.tsv",
            "stage2_scores": "analysis/plateau_joint/joint_holdout_scores.tsv",
            "stage2_predictions": "analysis/plateau_joint/joint_holdout_predictions.tsv",
            "stage2_seed_sensitivity": "analysis/plateau_joint/joint_cap_seed_sensitivity.tsv",
            "stage1_scores": "analysis/plateau_target/holdout_model_scores.tsv",
        },
        "numerical": {
            "quadrature": "Conditional on Z_p: Gauss-Hermite (production order 48) with a per-element order-80 convergence guard (tolerance 1e-7); flagged elements are recomputed by a multi-panel Gauss-Legendre rule (order 8) that splits at the saturation boundary and all detected 50% conditional-probability transitions. Reference rule: GH orders 80/128 and robust order 16.",
            "quantile_inversion": f"bisection, {BISECT_ITERS} iterations, nested upper bound total quantile",
            "relative_tolerance": NUM_TOL,
            "cdf_clip": 1e-15,
            "validation_fits": [list(x) for x in VALIDATION_FITS],
            "validation_k": list(CONVERGENCE_K),
            "k_grid": K_GRID.tolist(),
            "k_zero": "k=0 represents A=infinity (no cap); T=Y/(1+kY)",
            "near_optimal_relative_tolerance": NEAR_TOL,
        },
        "training_loss": {
            "definition": "Stage 2 audited mean pinball loss over the six-quantile grid [0.10,0.25,0.50,0.75,0.90,0.95] and the three components pi_total,pi_ch,pi_co",
            "fixed_estimate_profile": "Stage 2 fitted marginal parameters and rho held fixed; k varied",
            "bootstrap": {
                "seed": BOOT_SEED, "B": BOOT_B,
                "resampling": "taxa with replacement within each training set; refit both marginal location-scale models and rho; full fixed-profile k grid used for every replicate to avoid grid-resolution confounding",
                "fits": BOOT_FITS, "k_grid": BOOT_K_GRID.tolist(),
            },
        },
        "extrapolation_diagnostic": {
            "boundary": "each training set's maximum log10 census x_max=log10(max train Nc)-7",
            "perturbations": {
                "continue_continue": "continue fitted log10 Y and logit p sigma beyond x_max",
                "hold_T": "hold log10 Y sigma constant beyond x_max; continue logit p sigma",
                "hold_p": "continue log10 Y sigma; hold logit p sigma constant beyond x_max",
                "hold_both": "hold both sigmas constant beyond x_max",
                "unchanged": "unperturbed growth model; negative control for in-support predictions",
            },
            "regions": EXTRAP_REGIONS,
            "selection_rule": "perturbations fixed a priori; not selected by held-out outcomes",
        },
        "comparison_rules": {
            "q": [0.90, 0.95],
            "coverage": "unweighted fold mean and observation-weighted by n in the region",
            "reference": "Stage 1 per-component growth/cap and Stage 2 joint growth/cap; separate in-support, extrapolating and Nc>=1e7",
            "directions": "negative loss change is better; report ties separately",
        },
        "decision_criteria": [
            "deterministic component CDF convergence below numerical tolerance",
            "exact total nesting at k=0 and component coherence/ordering",
            "cap identification requires stable finite k with calibrated held-out gains across splits and masks",
            "bootstrap and seed uncertainty quantify statistical vs numerical resolution separately",
            "two-by-two perturbations are diagnostic, not biological identification",
        ],
    }
    (OUT / "stage3_design.json").write_text(json.dumps(design, indent=2))


def _predict_perturbed(test: pd.DataFrame, train: pd.DataFrame, model: dict,
                       perturbation: str):
    x_train = np.log10(train.nc.to_numpy(dtype=float)) - 7.0
    x_test = np.log10(test.nc.to_numpy(dtype=float)) - 7.0
    x_max = float(np.max(x_train))
    muT, sigT_full = mu_sig(x_test, model["params_T"])
    muP, sigP_full = mu_sig(x_test, model["params_p"])
    sigT_xmax = float(np.exp(model["params_T"][2] + model["params_T"][3] * x_max))
    sigP_xmax = float(np.exp(model["params_p"][2] + model["params_p"][3] * x_max))
    outside = x_test > x_max
    hold_T = perturbation in ("hold_T", "hold_both")
    hold_p = perturbation in ("hold_p", "hold_both")
    sigT = np.where(outside & hold_T, sigT_xmax, sigT_full)
    sigP = np.where(outside & hold_p, sigP_xmax, sigP_full)
    return deterministic_quantiles(muT, sigT, muP, sigP, model["rho"], 0.0, QTAIL)


def _regions(test: pd.DataFrame, train: pd.DataFrame):
    x_test = np.log10(test.nc.to_numpy(dtype=float)) - 7.0
    x_max = float(np.max(np.log10(train.nc.to_numpy(dtype=float)) - 7.0))
    nc = test.nc.to_numpy(dtype=float)
    return {
        "all": np.ones(len(test), dtype=bool),
        "in_support": x_test <= x_max,
        "extrapolating": x_test > x_max,
        "nc_ge_1e7": nc >= 1e7,
    }


def _score_arrays(test: pd.DataFrame, comp: str, q: float, pred: np.ndarray,
                  mask: np.ndarray):
    n = int(mask.sum())
    if n == 0:
        return None
    y = test[comp].to_numpy(dtype=float)[mask]
    p = np.asarray(pred)[mask]
    return dict(n=n, pinball_loss=float(s1.pinball_loss(y, p[:, None], np.array([q]))),
                coverage=float(np.mean(y <= p)))


def run_extrapolation(g, g_current):
    fits = pd.read_csv(STAGE2 / "joint_model_fits.tsv", sep="\t")
    hold_fits = fits[fits.split != "full_sample"].copy()
    jp = pd.read_csv(STAGE2 / "joint_holdout_predictions.tsv", sep="\t")
    rows = []
    neg_rows = []

    for _, fit in hold_fits.iterrows():
        mask_name = fit["mask"]
        split, group = fit["split"], fit["heldout_group"]
        df = get_mask_df(mask_name, g, g_current)
        train, test = s2.select_test_train(df, split, group)
        model = params_from_fit(fit)
        regs = _regions(test, train)
        q_cont = _predict_perturbed(test, train, model, "continue_continue")
        for pert in EXTRAP_PERTURBATIONS:
            qpred = _predict_perturbed(test, train, model, pert)
            # Negative control: perturbation must not change in-support predictions.
            if test[regs["in_support"]].shape[0] > 0:
                diffs = []
                for comp in s1.COMPONENTS:
                    diffs.append(float(np.max(np.abs(
                        qpred[comp][regs["in_support"]] - q_cont[comp][regs["in_support"]]
                    ))))
                neg_rows.append(dict(mask=mask_name, split=split, heldout_group=group,
                                     perturbation=pert, max_in_support_diff=max(diffs)))
            for comp in s1.COMPONENTS:
                for j, q in enumerate(QTAIL):
                    for reg in EXTRAP_REGIONS:
                        sc = _score_arrays(test, comp, float(q), qpred[comp][:, j], regs[reg])
                        if sc is None:
                            continue
                        rows.append(dict(mask=mask_name, split=split, heldout_group=group,
                                         region=reg, component=comp, quantile=float(q),
                                         model=f"extrap_{pert}", n=sc["n"],
                                         pinball_loss=sc["pinball_loss"], coverage=sc["coverage"]))

        # Audited Stage 2 baselines on the same test taxa and regions.
        jsub = jp[(jp["mask"] == mask_name) & (jp["split"] == split) &
                  (jp["heldout_group"] == group)]
        for mname in ("joint_growth", "joint_cap"):
            for comp in s1.COMPONENTS:
                for j, q in enumerate(QTAIL):
                    sub = jsub[(jsub["component"] == comp) & (jsub["quantile"] == float(q)) &
                               (jsub["model"] == mname)]
                    pred_map = dict(zip(sub.species, sub.prediction))
                    pred = np.array([pred_map.get(sp, np.nan) for sp in test.species], dtype=float)
                    if not np.all(np.isfinite(pred)):
                        raise RuntimeError(f"missing Stage 2 prediction for {mask_name} {split} {group}")
                    for reg in EXTRAP_REGIONS:
                        sc = _score_arrays(test, comp, float(q), pred, regs[reg])
                        if sc is None:
                            continue
                        rows.append(dict(mask=mask_name, split=split, heldout_group=group,
                                         region=reg, component=comp, quantile=float(q),
                                         model=mname, n=sc["n"],
                                         pinball_loss=sc["pinball_loss"], coverage=sc["coverage"]))

        # Audited Stage 1 growth/cap baselines. Stage 1 was primary legacy; we
        # also refit its exact per-component rule on the current-PAF sensitivity
        # responses to give a matched regional comparison.
        x_train = np.log10(train.nc.to_numpy(dtype=float)) - 7.0
        x_test = np.log10(test.nc.to_numpy(dtype=float)) - 7.0
        for comp in s1.COMPONENTS:
            y_train_log = np.log10(train[comp].to_numpy(dtype=float))
            pars = s1.fit_growth(x_train, y_train_log)
            cap = s1.fit_cap_A(x_train, y_train_log, pars)
            base = s1.predict_raw(x_test, pars)
            capped = s1.apply_cap(base, cap["A"])
            for mname, qmat in (("stage1_growth", base), ("stage1_cap", capped)):
                for j, q in enumerate(QTAIL):
                    qi = 4 if j == 0 else 5
                    for reg in EXTRAP_REGIONS:
                        sc = _score_arrays(test, comp, float(q), qmat[:, qi], regs[reg])
                        if sc is None:
                            continue
                        rows.append(dict(mask=mask_name, split=split, heldout_group=group,
                                         region=reg, component=comp, quantile=float(q),
                                         model=mname, n=sc["n"],
                                         pinball_loss=sc["pinball_loss"], coverage=sc["coverage"]))

    scores = pd.DataFrame(rows)
    scores.to_csv(OUT / "stage3_extrap_fold_scores.tsv", sep="\t", index=False)
    # Dedicated rows for the audited Nc>=1e7 threshold holdout (109 legacy taxa).
    th = scores[(scores["split"] == "census_holdout") &
                (scores["heldout_group"] == "nc_ge_1e7") &
                (scores["region"] == "all")].copy()
    th.to_csv(OUT / "stage3_threshold_holdout.tsv", sep="\t", index=False)
    th_rows = []
    for keys, d in th.groupby(["mask", "component", "quantile"]):
        vals = dict(zip(d["model"], d["pinball_loss"]))
        covs = dict(zip(d["model"], d["coverage"]))
        for pert in ("hold_T", "hold_p", "hold_both"):
            m = f"extrap_{pert}"
            if "extrap_continue_continue" in vals and m in vals:
                th_rows.append(dict(
                    mask=keys[0], component=keys[1], quantile=float(keys[2]),
                    perturbation=pert, n=int(d["n"].iloc[0]),
                    continue_loss=float(vals["extrap_continue_continue"]),
                    hold_loss=float(vals[m]),
                    relative_loss_change=float((vals[m] - vals["extrap_continue_continue"]) /
                                               vals["extrap_continue_continue"]),
                    continue_coverage=float(covs["extrap_continue_continue"]),
                    hold_coverage=float(covs[m]),
                    delta_coverage=float(covs[m] - covs["extrap_continue_continue"]),
                ))
    pd.DataFrame(th_rows).to_csv(OUT / "stage3_threshold_holdout_effects.tsv", sep="\t", index=False)
    neg = pd.DataFrame(neg_rows)
    neg.to_csv(OUT / "stage3_negative_control.tsv", sep="\t", index=False)

    # Aggregate across folds: unweighted fold mean loss/coverage and
    # observation-weighted coverage (weights = n in the region).
    sum_rows = []
    for keys, d in scores.groupby(["mask", "region", "component", "quantile", "model"]):
        sum_rows.append(dict(
            mask=keys[0], region=keys[1], component=keys[2], quantile=float(keys[3]),
            model=keys[4], n_folds=len(d), n_total=int(d.n.sum()),
            mean_pinball_loss=float(d.pinball_loss.mean()),
            pooled_pinball_loss=float(np.average(d.pinball_loss, weights=d.n)),
            mean_coverage=float(d.coverage.mean()),
            weighted_coverage=float(np.average(d.coverage, weights=d.n)),
        ))
    sm = pd.DataFrame(sum_rows)
    sm.to_csv(OUT / "stage3_region_summary.tsv", sep="\t", index=False)

    # Perturbation effects vs continue_continue, including the 2x2 interaction
    # on both pinball loss and observation-weighted coverage.
    wide = sm.pivot_table(index=["mask", "region", "component", "quantile"],
                          columns="model", values="mean_pinball_loss").reset_index()
    wide_pooled = sm.pivot_table(index=["mask", "region", "component", "quantile"],
                                 columns="model", values="pooled_pinball_loss").reset_index()
    wide_cov = sm.pivot_table(index=["mask", "region", "component", "quantile"],
                              columns="model", values="weighted_coverage").reset_index()
    pooled_map = {}
    for _, r in wide_pooled.iterrows():
        pooled_map[(r["mask"], r["region"], r["component"], float(r["quantile"]))] = r
    cov_map = {}
    for _, r in wide_cov.iterrows():
        cov_map[(r["mask"], r["region"], r["component"], float(r["quantile"]))] = r
    eff_rows = []
    for _, r in wide.iterrows():
        key = (r["mask"], r["region"], r["component"], float(r["quantile"]))
        cr = cov_map.get(key)
        pr = pooled_map.get(key)
        for pert in ("hold_T", "hold_p", "hold_both"):
            c = f"extrap_{pert}"
            if "extrap_continue_continue" in r and c in r:
                dcov = (float(cr[c] - cr["extrap_continue_continue"])
                        if cr is not None else np.nan)
                dpl = (float(pr[c] - pr["extrap_continue_continue"])
                       if pr is not None else np.nan)
                rpl = (float((pr[c] - pr["extrap_continue_continue"]) /
                             pr["extrap_continue_continue"])
                       if pr is not None and pr["extrap_continue_continue"] != 0 else np.nan)
                eff_rows.append(dict(
                    mask=r["mask"], region=r["region"], component=r["component"],
                    quantile=float(r["quantile"]), perturbation=pert,
                    delta_loss_vs_continue=float(r[c] - r["extrap_continue_continue"]),
                    relative_loss_vs_continue=float(
                        (r[c] - r["extrap_continue_continue"]) / r["extrap_continue_continue"]
                        if r["extrap_continue_continue"] != 0 else np.nan),
                    delta_pooled_loss_vs_continue=dpl,
                    relative_pooled_loss_vs_continue=rpl,
                    delta_weighted_coverage_vs_continue=dcov,
                ))
        try:
            inter = (r["extrap_hold_both"] - r["extrap_hold_T"] - r["extrap_hold_p"]
                     + r["extrap_continue_continue"])
            dcov_inter = (float(cr["extrap_hold_both"] - cr["extrap_hold_T"] -
                                cr["extrap_hold_p"] + cr["extrap_continue_continue"])
                          if cr is not None else np.nan)
            eff_rows.append(dict(
                mask=r["mask"], region=r["region"], component=r["component"],
                quantile=float(r["quantile"]), perturbation="interaction",
                delta_loss_vs_continue=float(inter), relative_loss_vs_continue=np.nan,
                delta_weighted_coverage_vs_continue=dcov_inter,
            ))
        except KeyError:
            pass
    pd.DataFrame(eff_rows).to_csv(OUT / "stage3_extrap_effects.tsv", sep="\t", index=False)

    # Straight comparison table against both audited stages (same mask/region/
    # component/quantile). Relative changes are model minus baseline over baseline.
    comp_rows = []
    for keys, d in sm.groupby(["mask", "region", "component", "quantile"]):
        vals = dict(zip(d["model"], d["mean_pinball_loss"]))
        covs = dict(zip(d["model"], d["weighted_coverage"]))
        mean_cov = dict(zip(d["model"], d["mean_coverage"]))
        for model, loss in vals.items():
            pooled_vals = dict(zip(d["model"], d["pooled_pinball_loss"]))
            row = dict(mask=keys[0], region=keys[1], component=keys[2],
                       quantile=float(keys[3]), model=model, mean_pinball_loss=float(loss),
                       pooled_pinball_loss=float(pooled_vals[model]),
                       mean_coverage=float(mean_cov[model]),
                       weighted_coverage=float(covs[model]))
            for base in ("joint_growth", "joint_cap", "stage1_growth", "stage1_cap"):
                if base in vals:
                    row[f"relative_loss_vs_{base}"] = float((loss - vals[base]) / vals[base]) if vals[base] else np.nan
            comp_rows.append(row)
    pd.DataFrame(comp_rows).to_csv(OUT / "stage3_region_model_comparison.tsv", sep="\t", index=False)
    print("wrote extrapolation diagnostic:", len(scores), "fold-region rows")
    return sm


def main():
    g = s1.load_primary()
    g_current = s2.current_paf_primary(g)
    fits = pd.read_csv(STAGE2 / "joint_model_fits.tsv", sep="\t")
    write_design()

    full_row = fits[(fits["mask"] == "legacy_primary") &
                    (fits["split"] == "full_sample")].iloc[0]
    model_full = params_from_fit(full_row)
    x_full = np.log10(g.nc.to_numpy(dtype=float)) - 7.0
    muT, sigT = mu_sig(x_full, model_full["params_T"])
    muP, sigP = mu_sig(x_full, model_full["params_p"])

    # Numerical convergence across multiple validation fits, masks and k
    # branches, including the current-PAF Greenspoon Coregonus blocker case.
    conv_tasks = []
    for vmask, vsplit, vgroup in VALIDATION_FITS:
        fit = fits[(fits["mask"] == vmask) & (fits["split"] == vsplit) &
                   (fits["heldout_group"] == vgroup)].iloc[0]
        vdf = get_train_df(vmask, vsplit, vgroup, g, g_current)
        for k in CONVERGENCE_K:
            conv_tasks.append((vmask, vsplit, vgroup, fit.to_dict(), vdf, float(k)))
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        conv_parts = list(ex.map(_conv_task, conv_tasks))
    conv_rows = [r for part in conv_parts for r in part]
    conv = pd.DataFrame(conv_rows)
    conv.to_csv(OUT / "stage3_numerical_convergence.tsv", sep="\t", index=False)
    prod_err = float(conv["max_rel_diff"].max())
    conv_ok = bool(prod_err < NUM_TOL)

    # Exact nesting at k=0 and component coherence.
    q0 = deterministic_quantiles(muT, sigT, muP, sigP, model_full["rho"], 0.0, LOSS_QS)
    total_check = total_quantiles(muT, sigT, 0.0, LOSS_QS)
    q1 = deterministic_quantiles(muT, sigT, muP, sigP, model_full["rho"], 1e-10, LOSS_QS)
    nesting = {comp: float(np.max(np.abs(q1[comp] - q0[comp]) /
                                 np.maximum(q0[comp], 1e-30)))
               for comp in s1.COMPONENTS}
    coherence = {
        "production_max_rel_diff": prod_err,
        "numerical_tolerance": NUM_TOL,
        "production_convergence_below_tolerance": conv_ok,
        "total_equals_analytic_k0": bool(np.max(np.abs(q0["pi_total"] - total_check)) == 0.0),
        "component_le_total_k0": bool(np.all(q0["pi_ch"] <= q0["pi_total"] + 1e-12) and
                                       np.all(q0["pi_co"] <= q0["pi_total"] + 1e-12)),
        "component_nonnegative": bool(np.all(q0["pi_ch"] >= 0) and np.all(q0["pi_co"] >= 0)),
        "quantiles_nondecreasing": bool(all(np.all(np.diff(q0[c], axis=1) >= -1e-12)
                                            for c in s1.COMPONENTS)),
        "nesting_max_rel_diff_k1e-10": nesting,
        "k0_component_quantiles": {c: q0[c][0].tolist() for c in s1.COMPONENTS},
    }
    (OUT / "stage3_validation.json").write_text(json.dumps(coherence, indent=2))

    # Machine-readable deterministic quantiles for the full legacy sample.
    qrows = []
    for k in K_GRID:
        q = deterministic_quantiles(muT, sigT, muP, sigP, model_full["rho"], k, LOSS_QS)
        for comp in s1.COMPONENTS:
            for j, qq in enumerate(LOSS_QS):
                for sp, val in zip(g.species, q[comp][:, j]):
                    qrows.append(dict(mask="legacy_primary", k=float(k),
                                      A=(float("inf") if k == 0 else float(1.0 / k)),
                                      species=sp, component=comp, quantile=float(qq),
                                      prediction=float(val)))
    pd.DataFrame(qrows).to_csv(OUT / "stage3_deterministic_quantiles_full.tsv", sep="\t", index=False)

    # k profiles with fixed Stage 2 fitted parameters (six-quantile objective).
    prof_tasks = []
    for _, fit in fits.iterrows():
        mask, split, group = fit["mask"], fit["split"], fit["heldout_group"]
        train = get_train_df(mask, split, group, g, g_current)
        prof_tasks.append((mask, split, group, fit.to_dict(), train))
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        prof_parts = list(ex.map(_profile_task, prof_tasks))
    prof_rows = [r for part in prof_parts for r in part]
    prof = pd.DataFrame(prof_rows)
    prof.to_csv(OUT / "stage3_k_profiles.tsv", sep="\t", index=False)
    near_rows = []
    for keys, d in prof.groupby(["mask", "split", "heldout_group"], dropna=False):
        nd = d[d.within_near]
        best = d.loc[d.loss.idxmin()]
        near_k = sorted(nd.k.tolist())
        near_rows.append(dict(
            mask=keys[0], split=keys[1], heldout_group=keys[2], n=int(d.n.iloc[0]),
            best_k=float(best.k), best_A=float(best.A), min_loss=float(best.loss),
            near_k_min=float(min(near_k)), near_k_max=float(max(near_k)),
            near_A_min=(float("inf") if max(near_k) == 0 else float(1.0 / max(near_k))),
            near_A_max=(float("inf") if min(near_k) == 0 else float(1.0 / min(near_k))),
            k0_within_near=bool(0.0 in near_k),
        ))
    pd.DataFrame(near_rows).to_csv(OUT / "stage3_near_optimal.tsv", sep="\t", index=False)

    # Deterministic reconciliation of all 150 audited Stage 2 seed results.
    seed = pd.read_csv(STAGE2 / "joint_cap_seed_sensitivity.tsv", sep="\t")
    seed_tasks = []
    for _, fit in fits.iterrows():
        mask, split, group = fit["mask"], fit["split"], fit["heldout_group"]
        sd = seed[(seed["mask"] == mask) & (seed["split"] == split) &
                  (seed["heldout_group"] == group)]
        if len(sd) == 0:
            continue
        train = get_train_df(mask, split, group, g, g_current)
        seed_tasks.append((mask, split, group, fit.to_dict(), train,
                           sd[["seed", "A_hat", "base_train_loss", "cap_train_loss"]].to_dict("records")))
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        seed_parts = list(ex.map(_seed_fit_task, seed_tasks))
    seed_rows = [r for part in seed_parts for r in part]
    pd.DataFrame(seed_rows).to_csv(OUT / "stage3_seed_reconciliation.tsv", sep="\t", index=False)

    # Training-only bootstrap with nuisance-parameter re-estimation.
    rng = np.random.default_rng(BOOT_SEED)
    boot_tasks = []
    for mask, split, group in BOOT_FITS:
        train = get_train_df(mask, split, group, g, g_current).reset_index(drop=True)
        for b in range(BOOT_B):
            idx = rng.integers(0, len(train), len(train)).tolist()
            boot_tasks.append((mask, split, group, b, train, idx))
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        boot_parts = list(ex.map(_boot_task, boot_tasks))
    boot_rows = [r for part in boot_parts for r in part]
    pb = pd.DataFrame(boot_rows)
    pb.to_csv(OUT / "stage3_bootstrap.tsv", sep="\t", index=False)
    bs = []
    for keys, d in pb.groupby(["mask", "split", "heldout_group"]):
        bs.append(dict(
            mask=keys[0], split=keys[1], heldout_group=keys[2], B=len(d),
            frac_best_k0=float((d.best_k == 0).mean()),
            k_best_median=float(d.best_k.median()),
            k_best_q05=float(d.best_k.quantile(.05)),
            k_best_q95=float(d.best_k.quantile(.95)),
            k_best_min=float(d.best_k.min()), k_best_max=float(d.best_k.max()),
            frac_k0_within_near=float(d.k0_within_near.mean()),
            near_k_min_median=float(d.near_k_min.median()),
            near_k_max_median=float(d.near_k_max.median()),
        ))
    pd.DataFrame(bs).to_csv(OUT / "stage3_bootstrap_summary.tsv", sep="\t", index=False)

    run_extrapolation(g, g_current)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
