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
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit, ndtr
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_joint as s2
import plateau_target as s1

OUT = ROOT / "analysis" / "plateau_stage3"
OUT.mkdir(parents=True, exist_ok=True)
STAGE1 = ROOT / "analysis" / "plateau_target"
STAGE2 = ROOT / "analysis" / "plateau_joint"

QTAIL = np.array([0.90, 0.95])
K_GRID = np.array([0.0, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0,
                   5.0, 10.0, 20.0, 100.0, 1000.0, 10000.0])
BOOT_K_GRID = np.array([0.0, 0.05, 0.5, 5.0, 50.0, 1000.0])
EXTRAP_PERTURBATIONS = ["continue_continue", "hold_T", "hold_p", "hold_both", "unchanged"]
EXTRAP_REGIONS = ["all", "in_support", "extrapolating", "nc_ge_1e7"]
BISECT_ITERS = 28
GH_ORDER = 40
ADAPT_ORDER = 48
ADAPT_K = 100.0
ADAPT_L = 10.0
ADAPT_Z0_ITERS = 18
CONVERGENCE_ORDERS = (16, 24, 32, 40, 48, 64, 96)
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


def gh_nodes(n: int):
    """Gauss-Hermite nodes and weights for a standard normal."""
    x, w = np.polynomial.hermite.hermgauss(int(n))
    return np.sqrt(2.0) * x, w / np.sqrt(np.pi)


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


def _component_cdf_gh(c: np.ndarray, muT, sigT, muP, sigP, rho: float,
                      component: str, k: float, order: int) -> np.ndarray:
    n, nq = c.shape
    c3 = c[:, :, None]
    pos = c3 > 0.0
    z, w = gh_nodes(order)
    Lp = muP[:, None, None] + sigP[:, None, None] * z[None, None, :]
    p = expit(np.clip(Lp, -700.0, 700.0))
    r = p if component == "pi_ch" else 1.0 - p
    if k > 0.0:
        not_capped = pos & (r > k * c3)
        ratio = np.where(not_capped, c3 / np.maximum(r - k * c3, 1e-300), 1.0)
    else:
        not_capped = pos & (r > 0.0)
        ratio = np.where(not_capped, c3 / np.maximum(r, 1e-300), 1.0)
    logYt = np.log10(np.clip(ratio, 1e-300, 1e300))
    cond_mean = muT[:, None, None] + sigT[:, None, None] * rho * z[None, None, :]
    sd = np.maximum(sigT * np.sqrt(max(0.0, 1.0 - rho * rho)), 1e-12)[:, None, None]
    P = ndtr((logYt - cond_mean) / sd)
    P = np.where(pos & ~not_capped, 1.0, P)
    P = np.where(~pos, 0.0, P)
    return np.sum(P * w[None, None, :], axis=2)


def _component_cdf_adaptive(c: np.ndarray, muT, sigT, muP, sigP, rho: float,
                            component: str, k: float, order: int) -> np.ndarray:
    n, nq = c.shape
    c3 = c[:, :, None]
    pos = c3 > 0.0
    sd = sigT * np.sqrt(max(0.0, 1.0 - rho * rho))

    # Locate the conditional-probability transition by solving
    # r(z) * Q(median Y | z) = c.  This is only a panel-location device.
    lo = np.full_like(c, -40.0)
    hi = np.full_like(c, 40.0)
    for _ in range(ADAPT_Z0_ITERS):
        z = 0.5 * (lo + hi)
        p = expit(muP[:, None] + sigP[:, None] * z)
        r = p if component == "pi_ch" else 1.0 - p
        Y = 10.0 ** (muT[:, None] + sigT[:, None] * rho * z)
        Q = Y / (1.0 + k * Y)
        val = r * Q - c
        if component == "pi_ch":
            lo = np.where(val < 0.0, z, lo)
            hi = np.where(val >= 0.0, z, hi)
        else:
            lo = np.where(val > 0.0, z, lo)
            hi = np.where(val <= 0.0, z, hi)
    z0 = 0.5 * (lo + hi)

    p = expit(muP[:, None] + sigP[:, None] * z0)
    r = p if component == "pi_ch" else 1.0 - p
    dpdz = p * (1.0 - p) * sigP[:, None]
    drdz = dpdz if component == "pi_ch" else -dpdz
    denom = np.maximum(r - k * c, 1e-300)
    dlogY = -(drdz / denom) / np.log(10.0)
    slope = np.abs(dlogY - sigT[:, None] * rho) / np.maximum(sd[:, None], 1e-12)
    width = np.clip(1.0 / np.maximum(slope, 1e-6), 1e-3, 20.0)

    b1 = np.clip(z0 - ADAPT_L * width, -10.0, 10.0)
    b2 = np.clip(z0 - 2.0 * width, -10.0, 10.0)
    b3 = np.clip(z0, -10.0, 10.0)
    b4 = np.clip(z0 + 2.0 * width, -10.0, 10.0)
    b5 = np.clip(z0 + ADAPT_L * width, -10.0, 10.0)
    edges = np.sort(np.stack([
        np.full_like(c, -10.0), b1, b2, b3, b4, b5, np.full_like(c, 10.0)
    ], axis=-1), axis=-1)

    xg, wg = np.polynomial.legendre.leggauss(int(order))
    ug = (xg + 1.0) / 2.0
    wg = wg / 2.0
    zs, ws = [], []
    for j in range(1, 5):
        a = edges[:, :, j]
        b = edges[:, :, j + 1]
        span = np.maximum(b - a, 0.0)
        zs.append(a[:, :, None] + span[:, :, None] * ug[None, None, :])
        ws.append(span[:, :, None] * wg[None, None, :])
    z = np.concatenate(zs, axis=2)
    weights = np.concatenate(ws, axis=2)

    def cond_prob(zv):
        Lp = muP[:, None, None] + sigP[:, None, None] * zv
        pz = expit(np.clip(Lp, -700.0, 700.0))
        rz = pz if component == "pi_ch" else 1.0 - pz
        if k > 0.0:
            not_capped = pos & (rz > k * c3)
            ratio = np.where(not_capped, c3 / np.maximum(rz - k * c3, 1e-300), 1.0)
        else:
            not_capped = pos & (rz > 0.0)
            ratio = np.where(not_capped, c3 / np.maximum(rz, 1e-300), 1.0)
        logYt = np.log10(np.clip(ratio, 1e-300, 1e300))
        mean = muT[:, None, None] + sigT[:, None, None] * rho * zv
        P = ndtr((logYt - mean) / np.maximum(sd[:, None, None], 1e-12))
        P = np.where(pos & ~not_capped, 1.0, P)
        return np.where(~pos, 0.0, P)

    P = cond_prob(z)
    phi = np.exp(-0.5 * z * z) / np.sqrt(2.0 * np.pi)
    central = np.sum(phi * P * weights, axis=2)

    def P_at(zv):
        Pv = cond_prob(zv[:, :, None])[:, :, 0]
        return np.where(~pos[:, :, 0], 0.0, Pv)

    Pb1 = P_at(b1)
    Pb5 = P_at(b5)
    tail = Pb1 * (ndtr(b1) - ndtr(-10.0)) + Pb5 * (ndtr(10.0) - ndtr(b5))
    return central + tail


def component_cdf(c: np.ndarray, muT, sigT, muP, sigP, rho: float,
                  component: str, k: float, order: int | None = None,
                  force_rule: str | None = None) -> np.ndarray:
    """CDF for pi_ch or pi_co at c (shape n_rows, n_quantiles)."""
    c = np.asarray(c, dtype=float)
    if c.ndim == 1:
        c = c[:, None]
    use_adaptive = (float(k) >= ADAPT_K) if force_rule is None else (force_rule == "adaptive")
    if not use_adaptive:
        N = GH_ORDER if order is None else int(order)
        out = _component_cdf_gh(c, muT, sigT, muP, sigP, rho, component, float(k), N)
    else:
        N = ADAPT_ORDER if order is None else int(order)
        out = _component_cdf_adaptive(c, muT, sigT, muP, sigP, rho, component, float(k), N)
    if force_rule is not None:
        # Used only by the convergence audit; normal calls hit the branch above.
        if force_rule == "gh" and (float(k) >= ADAPT_K):
            pass
    return out


def component_quantiles(muT, sigT, muP, sigP, rho: float, k: float,
                        qs: np.ndarray = QTAIL, component: str = "pi_ch",
                        order: int | None = None, force_rule: str | None = None):
    qs = np.asarray(qs, dtype=float)
    hi = total_quantiles(muT, sigT, k, qs) * (1.0 + 1e-12)
    lo = np.zeros_like(hi)
    for _ in range(BISECT_ITERS):
        mid = 0.5 * (lo + hi)
        F = component_cdf(mid, muT, sigT, muP, sigP, rho, component, k,
                          order=order, force_rule=force_rule)
        lo = np.where(F < qs[None, :], mid, lo)
        hi = np.where(F >= qs[None, :], mid, hi)
    return hi


def deterministic_quantiles(muT, sigT, muP, sigP, rho: float, k: float,
                            qs: np.ndarray = QTAIL, order: int | None = None,
                            force_rule: str | None = None):
    qs = np.asarray(qs, dtype=float)
    out = {"pi_total": total_quantiles(muT, sigT, k, qs)}
    out["pi_ch"] = component_quantiles(muT, sigT, muP, sigP, rho, k, qs, "pi_ch",
                                       order=order, force_rule=force_rule)
    out["pi_co"] = component_quantiles(muT, sigT, muP, sigP, rho, k, qs, "pi_co",
                                       order=order, force_rule=force_rule)
    return out


def deterministic_loss(df: pd.DataFrame, model: dict, k: float,
                       qs: np.ndarray = QTAIL, order: int | None = None) -> dict:
    x = np.log10(df.nc.to_numpy(dtype=float)) - 7.0
    muT, sigT = mu_sig(x, model["params_T"])
    muP, sigP = mu_sig(x, model["params_p"])
    q = deterministic_quantiles(muT, sigT, muP, sigP, model["rho"], k, qs, order=order)
    comps = {}
    total = 0.0
    for comp in s1.COMPONENTS:
        y = df[comp].to_numpy(dtype=float)
        losses = [s1.pinball_loss(y, q[comp][:, j:j + 1], np.array([qs[j]]))
                  for j in range(len(qs))]
        comps[comp] = float(np.mean(losses))
        total += comps[comp]
    return dict(loss=total / 3.0, pi_total=comps["pi_total"],
                pi_ch=comps["pi_ch"], pi_co=comps["pi_co"])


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
            "quadrature": "Conditional on Z_p: Gauss-Hermite for k<100 (production 40 nodes); transition-centred composite Gauss-Legendre with analytic normal tails for k>=100 (production 48 nodes per panel); convergence audited at orders 16,24,32,40,48,64,96",
            "quantile_inversion": f"bisection, {BISECT_ITERS} iterations, nested upper bound total quantile",
            "relative_tolerance": NUM_TOL,
            "cdf_clip": 1e-15,
            "adaptive_branch": {"k_threshold": ADAPT_K, "panels": 4, "half_width_in_transition_scale": ADAPT_L, "tail_limit": 10.0},
            "k_grid": K_GRID.tolist(),
            "k_zero": "k=0 represents A=infinity (no cap); T=Y/(1+kY)",
            "near_optimal_relative_tolerance": NEAR_TOL,
        },
        "training_loss": {
            "definition": "mean pinball loss over q90/q95 and the three components pi_total,pi_ch,pi_co",
            "fixed_estimate_profile": "Stage 2 fitted marginal parameters and rho held fixed; k varied",
            "bootstrap": {
                "seed": BOOT_SEED, "B": BOOT_B,
                "resampling": "taxa with replacement within each training set; refit both marginal location-scale models and rho",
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
            mean_coverage=float(d.coverage.mean()),
            weighted_coverage=float(np.average(d.coverage, weights=d.n)),
        ))
    sm = pd.DataFrame(sum_rows)
    sm.to_csv(OUT / "stage3_region_summary.tsv", sep="\t", index=False)

    # Perturbation effects vs continue_continue, including the 2x2 interaction
    # on both pinball loss and observation-weighted coverage.
    wide = sm.pivot_table(index=["mask", "region", "component", "quantile"],
                          columns="model", values="mean_pinball_loss").reset_index()
    wide_cov = sm.pivot_table(index=["mask", "region", "component", "quantile"],
                              columns="model", values="weighted_coverage").reset_index()
    cov_map = {}
    for _, r in wide_cov.iterrows():
        cov_map[(r["mask"], r["region"], r["component"], float(r["quantile"]))] = r
    eff_rows = []
    for _, r in wide.iterrows():
        key = (r["mask"], r["region"], r["component"], float(r["quantile"]))
        cr = cov_map.get(key)
        for pert in ("hold_T", "hold_p", "hold_both"):
            c = f"extrap_{pert}"
            if "extrap_continue_continue" in r and c in r:
                dcov = (float(cr[c] - cr["extrap_continue_continue"])
                        if cr is not None else np.nan)
                eff_rows.append(dict(
                    mask=r["mask"], region=r["region"], component=r["component"],
                    quantile=float(r["quantile"]), perturbation=pert,
                    delta_loss_vs_continue=float(r[c] - r["extrap_continue_continue"]),
                    relative_loss_vs_continue=float(
                        (r[c] - r["extrap_continue_continue"]) / r["extrap_continue_continue"]
                        if r["extrap_continue_continue"] != 0 else np.nan),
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
            row = dict(mask=keys[0], region=keys[1], component=keys[2],
                       quantile=float(keys[3]), model=model, mean_pinball_loss=float(loss),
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

    # Numerical convergence across the frozen orders, including both branches.
    conv_rows = []
    for k in (0.0, 1.0, 50.0, 100.0, 1000.0, 10000.0):
        ref = deterministic_quantiles(muT, sigT, muP, sigP, model_full["rho"], k, QTAIL, order=96)
        for order in CONVERGENCE_ORDERS:
            pred = deterministic_quantiles(muT, sigT, muP, sigP, model_full["rho"], k, QTAIL, order=order)
            for comp in s1.COMPONENTS:
                rel = np.max(np.abs(pred[comp] - ref[comp]) /
                             np.maximum(ref[comp], 1e-30))
                conv_rows.append(dict(k=k, order=order, branch=("adaptive" if k >= ADAPT_K else "gh"),
                                      component=comp, max_rel_diff=float(rel),
                                      production=(order == (ADAPT_ORDER if k >= ADAPT_K else GH_ORDER))))
    conv = pd.DataFrame(conv_rows)
    conv.to_csv(OUT / "stage3_numerical_convergence.tsv", sep="\t", index=False)
    prod_err = float(conv.loc[conv.production, "max_rel_diff"].max())
    conv_ok = bool(prod_err < NUM_TOL)

    # Exact nesting at k=0 and component coherence.
    q0 = deterministic_quantiles(muT, sigT, muP, sigP, model_full["rho"], 0.0, QTAIL)
    total_check = total_quantiles(muT, sigT, 0.0, QTAIL)
    q1 = deterministic_quantiles(muT, sigT, muP, sigP, model_full["rho"], 1e-10, QTAIL)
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
        q = deterministic_quantiles(muT, sigT, muP, sigP, model_full["rho"], k, QTAIL)
        for comp in s1.COMPONENTS:
            for j, qq in enumerate(QTAIL):
                for sp, val in zip(g.species, q[comp][:, j]):
                    qrows.append(dict(mask="legacy_primary", k=float(k),
                                      A=(float("inf") if k == 0 else float(1.0 / k)),
                                      species=sp, component=comp, quantile=float(qq),
                                      prediction=float(val)))
    pd.DataFrame(qrows).to_csv(OUT / "stage3_deterministic_quantiles_full.tsv", sep="\t", index=False)

    # k profiles with fixed Stage 2 fitted parameters.
    prof_rows = []
    for _, fit in fits.iterrows():
        mask, split, group = fit["mask"], fit["split"], fit["heldout_group"]
        train = get_train_df(mask, split, group, g, g_current)
        model = params_from_fit(fit)
        losses = []
        for k in K_GRID:
            loss = deterministic_loss(train, model, k, QTAIL)
            losses.append((float(k), loss))
        min_loss = min(v["loss"] for _, v in losses)
        near = [k for k, v in losses if (v["loss"] - min_loss) <= NEAR_TOL * min_loss]
        for k, v in losses:
            prof_rows.append(dict(
                mask=mask, split=split, heldout_group=group, n=len(train),
                k=float(k), A=(float("inf") if k == 0 else float(1.0 / k)),
                loss=v["loss"], pi_total_loss=v["pi_total"],
                pi_ch_loss=v["pi_ch"], pi_co_loss=v["pi_co"],
                min_loss=min_loss, delta_loss=v["loss"] - min_loss,
                within_near=(float(k) in near),
            ))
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

    # Deterministic seed reconciliation.
    seed_rows = []
    seed = pd.read_csv(STAGE2 / "joint_cap_seed_sensitivity.tsv", sep="\t")
    for mask, split, group in BOOT_FITS:
        fit = fits[(fits["mask"] == mask) & (fits["split"] == split) &
                   (fits["heldout_group"] == group)].iloc[0]
        train = get_train_df(mask, split, group, g, g_current)
        model = params_from_fit(fit)
        base = deterministic_loss(train, model, 0.0)["loss"]
        sd = seed[(seed["mask"] == mask) & (seed["split"] == split) &
                  (seed["heldout_group"] == group)]
        for _, sr in sd.iterrows():
            A = float(sr.A_hat)
            k = 0.0 if not np.isfinite(A) else 1.0 / A
            loss = deterministic_loss(train, model, k)["loss"]
            seed_rows.append(dict(mask=mask, split=split, heldout_group=group,
                                  seed=int(sr.seed), A_hat=A, k=k,
                                  deterministic_loss=loss,
                                  deterministic_relative_change=float((loss - base) / base),
                                  simulation_relative_change=float(
                                      (float(sr.cap_train_loss) - float(sr.base_train_loss)) /
                                      float(sr.base_train_loss))))
    pd.DataFrame(seed_rows).to_csv(OUT / "stage3_seed_reconciliation.tsv", sep="\t", index=False)

    # Training-only bootstrap with nuisance-parameter re-estimation.
    boot_rows = []
    rng = np.random.default_rng(BOOT_SEED)
    for mask, split, group in BOOT_FITS:
        train = get_train_df(mask, split, group, g, g_current).reset_index(drop=True)
        for b in range(BOOT_B):
            idx = rng.integers(0, len(train), len(train))
            sample = train.iloc[idx].copy()
            sample["nc"] = sample["nc"].to_numpy(dtype=float)
            model = s2.fit_joint(sample)
            losses = []
            for k in BOOT_K_GRID:
                L = deterministic_loss(sample, model, float(k), QTAIL)["loss"]
                losses.append((float(k), L))
            best_k, best_loss = min(losses, key=lambda kv: kv[1])
            near = [k for k, L in losses if L - best_loss <= NEAR_TOL * best_loss]
            boot_rows.append(dict(mask=mask, split=split, heldout_group=group,
                                  bootstrap=b, best_k=float(best_k),
                                  best_A=(float("inf") if best_k == 0 else float(1.0 / best_k)),
                                  best_loss=float(best_loss),
                                  near_k_min=float(min(near)), near_k_max=float(max(near)),
                                  k0_within_near=bool(0.0 in near)))
    pb = pd.DataFrame(boot_rows)
    pb.to_csv(OUT / "stage3_bootstrap.tsv", sep="\t", index=False)
    bs = []
    for keys, d in pb.groupby(["mask", "split", "heldout_group"]):
        finite = d.loc[np.isfinite(d.best_k)]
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
