#!/usr/bin/env python3
"""Stage 2 joint history-clock and mutation-spectrum model for the plateau.

Model:
  log10 T = a_T + b_T*x + exp(c_T + d_T*x) * Z_T
  logit p = a_p + b_p*x + exp(c_p + d_p*x) * Z_p
with (Z_T, Z_p) bivariate standard normal correlation rho, x = log10(Nc)-7.
Then pi_total=T, pi_ch=p*T, pi_co=(1-p)*T exactly. Marginals are fitted by
pinball loss on a shared quantile grid; rho is estimated from training
standardized residuals. Predictions use a fixed, reproducible bivariate-normal
draw sample; component predictions come from the same draws. A matched cap
variant applies T=Y/(1+Y/A) to the latent positive scale Y=T, learning A on
training taxa only and allowing A=infinity.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import expit

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_target as s1  # stage-1 audited utilities and frozen sample

OUT = ROOT / "analysis" / "plateau_joint"
OUT.mkdir(parents=True, exist_ok=True)
STAGE1 = ROOT / "analysis" / "plateau_target"
STAGE1_DESIGN = json.loads((STAGE1 / "frozen_design.json").read_text())
STAGE1_SCORES = pd.read_csv(STAGE1 / "holdout_scores.tsv", sep="\t") if (STAGE1 / "holdout_scores.tsv").exists() else pd.read_csv(STAGE1 / "holdout_model_scores.tsv", sep="\t")
STAGE1_HOLDOUT = pd.read_csv(STAGE1 / "holdout_model_scores.tsv", sep="\t")
CUTOFFS = (1e4, 1e5, 1e6, 1e7)
QGRID = s1.QUANTILES
QEVAL = np.array([0.90, 0.95])
N_DRAWS = 2048
SEED = 20261226
SEED_SENSITIVITY = (20261226, 20261227, 20261228, 20261229, 20261230)
# Fixed bivariate normal base sample. The same draws are used for every row
# and every model so predictions are deterministic and ordered by construction.
RNG = np.random.default_rng(SEED)
BASE_Z = RNG.standard_normal((N_DRAWS, 2))


def mu_sigma(x: np.ndarray, params: np.ndarray):
    a, b, c, d = params
    return a + b * x, np.exp(c + d * x)


def fit_joint(df: pd.DataFrame) -> dict:
    """Fit marginal location-scale models and training residual correlation."""
    x = np.log10(df.nc.to_numpy(dtype=float)) - 7.0
    T = df.pi_total.to_numpy(dtype=float)
    p = np.clip(df.pi_ch.to_numpy(dtype=float) / T, 1e-6, 1.0 - 1e-6)
    yT = np.log10(T)
    yP = np.log(p / (1.0 - p))
    params_T = s1.fit_growth(x, yT)
    params_p = s1.fit_growth(x, yP)
    mT, sT = mu_sigma(x, params_T)
    mP, sP = mu_sigma(x, params_p)
    zT = (yT - mT) / sT
    zP = (yP - mP) / sP
    rho = float(np.clip(np.corrcoef(zT, zP)[0, 1], -0.95, 0.95))
    return {
        "params_T": [float(v) for v in params_T],
        "params_p": [float(v) for v in params_p],
        "rho": rho,
        "n_train": int(len(df)),
    }


def joint_draws(x: np.ndarray, model: dict, n_draws: int = N_DRAWS, base_z: np.ndarray | None = None):
    """Draw coherent (T, p, total, ch, co) arrays: shape (n_rows, n_draws)."""
    zz = BASE_Z if base_z is None else base_z
    z1 = zz[:n_draws, 0]
    z2 = zz[:n_draws, 1]
    rho = model["rho"]
    zp = rho * z1 + np.sqrt(max(0.0, 1.0 - rho * rho)) * z2
    mT, sT = mu_sigma(x, np.asarray(model["params_T"], dtype=float))
    mP, sP = mu_sigma(x, np.asarray(model["params_p"], dtype=float))
    T = 10.0 ** (mT[:, None] + sT[:, None] * z1[None, :])
    P = expit(mP[:, None] + sP[:, None] * zp[None, :])
    return T, P


def quantiles_from_draws(T: np.ndarray, P: np.ndarray, qs: np.ndarray = QGRID) -> dict:
    """Component quantile predictions from the same joint draws."""
    arrays = {
        "pi_total": T,
        "pi_ch": P * T,
        "pi_co": (1.0 - P) * T,
    }
    return {name: np.quantile(arr, qs, axis=1).T for name, arr in arrays.items()}


def joint_loss_for_draws(T: np.ndarray, P: np.ndarray, obs: dict, qs: np.ndarray) -> float:
    qpred = quantiles_from_draws(T, P, qs)
    losses = [s1.pinball_loss(obs[c], qpred[c], qs) for c in s1.COMPONENTS]
    return float(np.mean(losses))


def fit_cap_A(train: pd.DataFrame, model: dict, n_draws: int = N_DRAWS,
              base_z: np.ndarray | None = None) -> dict:
    """Learn A on training taxa for T=Y/(1+Y/A), allowing A=infinity."""
    x = np.log10(train.nc.to_numpy(dtype=float)) - 7.0
    T, P = joint_draws(x, model, n_draws, base_z)
    obs = {c: train[c].to_numpy(dtype=float) for c in s1.COMPONENTS}
    base_loss = joint_loss_for_draws(T, P, obs, QGRID)
    max_T = float(train.pi_total.max())
    lo_val = max_T * 1.000001
    hi_val = max(1.0, max_T * 1.0e4)
    lo, hi = float(np.log(lo_val)), float(np.log(hi_val))

    def loss_logA(logA: float) -> float:
        A = float(np.exp(logA))
        Tcap = T / (1.0 + T / A)
        return joint_loss_for_draws(Tcap, P, obs, QGRID)

    opt = minimize_scalar(loss_logA, bounds=(lo, hi), method="bounded",
                          options={"xatol": 1e-9})
    A_hat = float(np.exp(opt.x)) if opt.success else float("inf")
    cap_loss = float(opt.fun) if opt.success else base_loss
    at_upper = bool(np.isfinite(A_hat) and abs(np.log(A_hat) - hi) < 1e-6)
    if at_upper or cap_loss >= base_loss - 1e-14:
        A_hat = float("inf")
        cap_loss = base_loss
    return {
        "A": A_hat,
        "A_over_max": (float(A_hat / max_T) if np.isfinite(A_hat) else float("inf")),
        "base_train_loss": base_loss,
        "cap_train_loss": cap_loss,
        "A_at_upper": at_upper,
    }


def evaluate_fold(train: pd.DataFrame, test: pd.DataFrame, split: str,
                  heldout_group: str, mask_name: str):
    """Fit on training, score coherent joint growth and cap predictions on test."""
    x_test = np.log10(test.nc.to_numpy(dtype=float)) - 7.0
    model = fit_joint(train)
    cap = fit_cap_A(train, model)
    T_test, P_test = joint_draws(x_test, model)
    qpred_growth = quantiles_from_draws(T_test, P_test, QEVAL)
    Tcap_test = (T_test / (1.0 + T_test / cap["A"])) if np.isfinite(cap["A"]) else T_test
    qpred_cap = quantiles_from_draws(Tcap_test, P_test, QEVAL)
    train_max = float(train.nc.max())
    n_above = int((test.nc.to_numpy(dtype=float) > train_max).sum())
    rows = []
    pred_rows = []
    for ci, comp in enumerate(s1.COMPONENTS):
        y = test[comp].to_numpy(dtype=float)
        for qi, q in enumerate(QEVAL):
            for mname, qmat in (("joint_growth", qpred_growth[comp]),
                                ("joint_cap", qpred_cap[comp])):
                pred = qmat[:, qi]
                loss = s1.pinball_loss(y, pred[:, None], np.array([q]))
                rows.append(dict(
                    mask=mask_name, split=split, heldout_group=heldout_group,
                    component=comp, quantile=float(q), model=mname,
                    n_train=len(train), n_test=len(test),
                    pinball_loss=float(loss),
                    coverage=float(np.mean(y <= pred)),
                    exceedance=float(np.mean(y > pred)),
                    A_hat=(cap["A"] if mname == "joint_cap" else float("inf")),
                    A_over_max=(cap["A_over_max"] if mname == "joint_cap" else float("inf")),
                    rho=model["rho"],
                    train_nc_max=train_max, test_nc_max=float(test.nc.max()),
                    n_test_above_train_max=n_above,
                    test_extrapolates=bool(n_above > 0),
                ))
                for sp, vals in zip(test.species, pred):
                    pred_rows.append(dict(mask=mask_name, split=split,
                                          heldout_group=heldout_group,
                                          species=sp, component=comp,
                                          quantile=float(q), model=mname,
                                          prediction=float(vals)))
    fit_row = dict(
        mask=mask_name, split=split, heldout_group=heldout_group,
        n_train=len(train), n_test=len(test), rho=model["rho"],
        a_T=model["params_T"][0], b_T=model["params_T"][1],
        c_T=model["params_T"][2], d_T=model["params_T"][3],
        a_p=model["params_p"][0], b_p=model["params_p"][1],
        c_p=model["params_p"][2], d_p=model["params_p"][3],
        A_hat=cap["A"], A_over_max=cap["A_over_max"],
        base_train_loss=cap["base_train_loss"], cap_train_loss=cap["cap_train_loss"],
        A_at_upper=cap["A_at_upper"],
    )
    return rows, pred_rows, fit_row


def holdout_groups():
    groups = (STAGE1_HOLDOUT[["split", "heldout_group"]]
              .drop_duplicates().sort_values(["split", "heldout_group"]))
    return list(groups.itertuples(index=False, name=None))


def select_test_train(df: pd.DataFrame, split: str, group: str):
    if split == "clade_holdout":
        m = df.clade == group
    elif split == "source_holdout":
        m = df.census_source_group == group
    elif split == "quality_holdout":
        m = (df.flag == 0) if group == "screened_flag0" else (df.flag == 1)
    elif split == "census_holdout":
        cutoff = 1e6 if group == "nc_ge_1e6" else 1e7
        m = df.nc >= cutoff
    else:
        raise ValueError(split)
    return df.loc[~m].copy(), df.loc[m].copy()


def current_paf_primary(df_primary: pd.DataFrame) -> pd.DataFrame:
    cur = pd.read_csv(ROOT / "results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv", sep="\t")
    m = df_primary.merge(cur[["species", "pi_core", "ratio_core"]], on="species", how="inner", validate="one_to_one",
                         suffixes=("", "_new"))
    m["pi_total"] = m.pi_core_new
    m["pi_co"] = m.pi_core_new / (1.0 + m.ratio_core_new)
    m["pi_ch"] = m.pi_total - m.pi_co
    return m.drop(columns=["pi_core_new", "ratio_core_new"]).reset_index(drop=True)


def run_holdouts(df: pd.DataFrame, mask_name: str):
    scores, preds, fits = [], [], []
    for split, group in holdout_groups():
        train, test = select_test_train(df, split, group)
        if len(test) == 0:
            continue
        s, p, f = evaluate_fold(train, test, split, group, mask_name)
        scores += s
        preds += p
        fits.append(f)
    return pd.DataFrame(scores), pd.DataFrame(preds), pd.DataFrame(fits)


def full_fit_row(df: pd.DataFrame, mask_name: str):
    model = fit_joint(df)
    cap = fit_cap_A(df, model)
    x = np.log10(df.nc.to_numpy(dtype=float)) - 7.0
    T, P = joint_draws(x, model)
    Tcap = (T / (1.0 + T / cap["A"])) if np.isfinite(cap["A"]) else T
    obs = {c: df[c].to_numpy(dtype=float) for c in s1.COMPONENTS}
    return dict(
        mask=mask_name, split="full_sample", heldout_group="full",
        n=len(df), rho=model["rho"],
        a_T=model["params_T"][0], b_T=model["params_T"][1],
        c_T=model["params_T"][2], d_T=model["params_T"][3],
        a_p=model["params_p"][0], b_p=model["params_p"][1],
        c_p=model["params_p"][2], d_p=model["params_p"][3],
        A_hat=cap["A"], A_over_max=cap["A_over_max"],
        base_train_loss=cap["base_train_loss"], cap_train_loss=cap["cap_train_loss"],
        A_at_upper=cap["A_at_upper"],
    )


def interval_sensitivity(g: pd.DataFrame):
    intervals = s1.build_census_intervals(g)
    rows = []
    for endpoint in ("point", "low", "high"):
        gg = g.copy()
        if endpoint != "point":
            for _, rec in intervals.iterrows():
                gg.loc[gg.species == rec.species, "nc"] = rec[endpoint]
        fit = full_fit_row(gg, f"interval_{endpoint}")
        fit["endpoint"] = endpoint
        fit["n_intervals"] = len(intervals)
        rows.append(fit)
    return pd.DataFrame(rows)


def observable_summary(g: pd.DataFrame):
    """Three-cut ordering and GC-class ratio diagnostics from committed columns."""
    total = g.pi_core.to_numpy(dtype=float)
    transition = total * g.ts_core.to_numpy(dtype=float)
    conserving = total / (1.0 + g.ratio_core.to_numpy(dtype=float))
    changing_tv = total - transition - conserving
    ratio = changing_tv / conserving
    rows = []
    for label, mask in [("all_primary", np.ones(len(g), dtype=bool)),
                        ("screened", g.flag.to_numpy() == 0),
                        ("high_census", g.nc.to_numpy() >= 1e7)]:
        r = ratio[mask]
        rows.append(dict(sample=label, n=int(mask.sum()),
                         ratio_lt1=int(np.sum(r < 1)),
                         ratio_gt1=int(np.sum(r > 1)),
                         ratio_median=float(np.median(r)),
                         ratio_min=float(np.min(r)),
                         ratio_max=float(np.max(r))))
    return pd.DataFrame(rows)


def main():
    g = s1.load_primary()
    design = {
        "stage": "dialectic-2026-12-26-stage-2",
        "source_documents": [
            "docs/plateau-closure-review-2026-12-26.md",
            "docs/passenger-c-m.md",
            "docs/plateau-alternatives.md",
            "docs/plateau-synthesis.md",
        ],
        "stage1_frozen_design": "analysis/plateau_target/frozen_design.json",
        "stage1_frozen_design_sha256": __import__("hashlib").sha256((STAGE1 / "frozen_design.json").read_bytes()).hexdigest(),
        "holdout_groups": {sp: sorted(STAGE1_HOLDOUT.loc[STAGE1_HOLDOUT["split"] == sp, "heldout_group"].unique().tolist())
                           for sp in sorted(STAGE1_HOLDOUT["split"].unique())},
        "primary_sample": STAGE1_DESIGN["primary_definition"],
        "n_primary": len(g),
        "mask_specification": STAGE1_DESIGN["mask_specification"],
        "census_uncertainty": STAGE1_DESIGN["census_uncertainty"],
        "model_family": {
            "x": "log10(Nc) - 7",
            "T_model": "log10 T = a_T + b_T*x + exp(c_T + d_T*x)*Z_T",
            "p_model": "logit p = a_p + b_p*x + exp(c_p + d_p*x)*Z_p",
            "identities": "pi_total=T; pi_ch=p*T; pi_co=(1-p)*T",
            "dependence": "bivariate standard normal (Z_T, Z_p), correlation rho estimated from training standardized residuals; fixed draw seed 20261226, 2048 draws",
            "marginal_fit": "pinball loss on grid 0.10,0.25,0.50,0.75,0.90,0.95; linear location and positive log-linear spread on log10 T and logit p",
            "ordered_quantiles": "draw coherent triples; take empirical quantiles columnwise; ordered by construction",
            "cap_comparison": "T_cap=Y/(1+Y/A), Y=unbounded latent scale from joint model; A learned on training only, allowing infinity",
            "fit_scope": "all parameters and A use training taxa only; no heldout test rows enter fitting",
        },
        "comparison_rules": {
            "baseline": "audited Stage 1 per-component growth and cap losses in analysis/plateau_target/holdout_model_scores.tsv",
            "holdouts": "same split/group definitions as Stage 1; q90/q95 original-scale pinball loss; weighted and unweighted coverage; component-specific; in-support vs extrapolating",
            "cap_preference": "favor joint cap only with reproducible lower q90/q95 loss across splits, calibrated exceedances and identifiable finite A; otherwise report inconclusive/negative",
        },
        "acceptance_criteria": [
            "component identities hold in every draw and quantiles are nondecreasing",
            "training-only fitting and reproducible scores",
            "joint non-saturating model evaluated against Stage 1 baselines and matched joint cap",
            "GC-conserving performance reported separately; extrapolation and interval/mask sensitivity flagged",
        ],
        "cutoffs": list(CUTOFFS),
        "seed": SEED,
        "seed_sensitivity": list(SEED_SENSITIVITY),
        "n_draws": N_DRAWS,
        "cap_uncertainty_method": "fold/mask/cutoff/interval variation plus fixed-parameter draw-seed sensitivity",
    }
    (OUT / "stage2_design.json").write_text(json.dumps(design, indent=2))

    full = full_fit_row(g, "legacy_primary")
    # Component identity/order validation from the full fit's draws.
    model = fit_joint(g)
    x = np.log10(g.nc.to_numpy(dtype=float)) - 7.0
    T, P = joint_draws(x, model)
    ch = P * T
    co = (1.0 - P) * T
    q = quantiles_from_draws(T, P, QGRID)
    validation = {
        "max_abs_component_identity": float(np.max(np.abs(ch + co - T))),
        "quantiles_nondecreasing": bool(all(np.all(np.diff(q[c], axis=1) >= -1e-12) for c in s1.COMPONENTS)),
        "draws": N_DRAWS,
        "seed": SEED,
    }
    (OUT / "joint_validation.json").write_text(json.dumps(validation, indent=2))

    # Primary legacy holdouts and matched current-PAF sensitivity.
    all_scores, all_preds, all_fits = [], [], []
    for mask_name, df in (("legacy_primary", g), ("current_paf_matched", current_paf_primary(g))):
        sc, pr, ft = run_holdouts(df, mask_name)
        all_scores.append(sc)
        all_preds.append(pr)
        all_fits.append(ft)
        full_row = full_fit_row(df, mask_name)
        all_fits.append(pd.DataFrame([full_row]))
    scores = pd.concat(all_scores, ignore_index=True)
    preds = pd.concat(all_preds, ignore_index=True)
    fits = pd.concat(all_fits, ignore_index=True)
    scores.to_csv(OUT / "joint_holdout_scores.tsv", sep="\t", index=False)
    preds.to_csv(OUT / "joint_holdout_predictions.tsv", sep="\t", index=False)
    fits.to_csv(OUT / "joint_model_fits.tsv", sep="\t", index=False)

    # Compare joint model with audited Stage 1 baseline on legacy primary.
    stage1 = STAGE1_HOLDOUT.copy()
    stage1 = stage1[(stage1["quantile"].isin([0.90, 0.95])) &
                    (stage1["model"].isin(["growth", "cap"]))].copy()
    j = scores[scores["mask"] == "legacy_primary"].copy()
    wide = j.pivot_table(index=["split", "heldout_group", "component", "quantile"],
                         columns="model", values="pinball_loss").reset_index()
    s1w = stage1.pivot_table(index=["split", "heldout_group", "component", "quantile"],
                             columns="model", values="pinball_loss").reset_index()
    comp = wide.merge(s1w, on=["split", "heldout_group", "component", "quantile"],
                      suffixes=("_joint", "_stage1"), validate="one_to_one")
    comp["joint_growth_minus_stage1_growth"] = comp["joint_growth"] - comp["growth"]
    comp["joint_cap_minus_stage1_cap"] = comp["joint_cap"] - comp["cap"]
    comp["joint_cap_minus_joint_growth"] = comp["joint_cap"] - comp["joint_growth"]
    comp["relative_joint_growth"] = comp["joint_growth_minus_stage1_growth"] / comp["growth"]
    comp["relative_joint_cap"] = comp["joint_cap_minus_stage1_cap"] / comp["cap"]
    comp["relative_cap_vs_joint_growth"] = comp["joint_cap_minus_joint_growth"] / comp["joint_growth"]
    comp.to_csv(OUT / "joint_vs_stage1_comparison.tsv", sep="\t", index=False)

    # Calibration summaries (weighted by n_test and unweighted cell means).
    cal_rows = []
    for keys, d in scores.groupby(["mask", "split", "quantile", "model"]):
        w = d.n_test.to_numpy()
        cal_rows.append(dict(
            mask=keys[0], split=keys[1], quantile=keys[2], model=keys[3],
            mean_pinball_loss=float(d.pinball_loss.mean()),
            mean_coverage=float(d.coverage.mean()),
            mean_exceedance=float(d.exceedance.mean()),
            weighted_coverage=float(np.average(d.coverage, weights=w)),
            weighted_exceedance=float(np.average(d.exceedance, weights=w)),
            n=len(d),
        ))
    pd.DataFrame(cal_rows).to_csv(OUT / "joint_calibration_summary.tsv", sep="\t", index=False)

    # Mask sensitivity summary: mean scores by mask/split/model/quantile.
    ms = (scores.groupby(["mask", "split", "model", "quantile"])
          .agg(mean_loss=("pinball_loss", "mean"),
               mean_coverage=("coverage", "mean"),
               mean_exceedance=("exceedance", "mean"),
               n=("pinball_loss", "size")).reset_index())
    ms.to_csv(OUT / "joint_mask_sensitivity.tsv", sep="\t", index=False)

    # Cutoff sensitivity for the joint model.
    cut_rows = []
    for cutoff in CUTOFFS:
        gg = g[g.nc >= cutoff].copy()
        fit = full_fit_row(gg, f"cutoff_{int(cutoff)}")
        fit["cutoff"] = cutoff
        cut_rows.append(fit)
    pd.DataFrame(cut_rows).to_csv(OUT / "joint_cutoff_sensitivity.tsv", sep="\t", index=False)

    # Interval sensitivity for all Stage 1 qualified intervals.
    interval_sensitivity(g).to_csv(OUT / "joint_interval_sensitivity.tsv", sep="\t", index=False)
    observable_summary(g).to_csv(OUT / "joint_observables.tsv", sep="\t", index=False)

    # Compact summaries of the three held-out comparisons.
    summary_rows = []
    for label, col in (
        ("joint_growth_vs_stage1_growth", "relative_joint_growth"),
        ("joint_cap_vs_stage1_cap", "relative_joint_cap"),
        ("joint_cap_vs_joint_growth", "relative_cap_vs_joint_growth"),
    ):
        for (split, q), d in comp.groupby(["split", "quantile"]):
            better = int((d[col] < -1e-15).sum())
            worse = int((d[col] > 1e-15).sum())
            ties = int(len(d) - better - worse)
            summary_rows.append(dict(
                comparison=label, split=split, quantile=q,
                mean_relative_change=float(d[col].mean()),
                min_relative_change=float(d[col].min()),
                max_relative_change=float(d[col].max()),
                n_better=better, n_worse=worse, n_ties=ties, n=len(d),
            ))
    pd.DataFrame(summary_rows).to_csv(OUT / "joint_holdout_summary.tsv", sep="\t", index=False)

    # Cap-scale stability by mask and holdout split, including full-sample rows.
    cap_stab = []
    for (mask, split), d in fits.groupby(["mask", "split"], dropna=False):
        finite = d.loc[np.isfinite(d.A_hat)]
        cap_stab.append(dict(
            mask=mask, split=str(split), n_fits=len(d),
            n_finite_A=len(finite),
            n_infinite_A=int((~np.isfinite(d.A_hat)).sum()),
            A_min=float(finite.A_hat.min()) if len(finite) else np.nan,
            A_median=float(finite.A_hat.median()) if len(finite) else np.nan,
            A_max=float(finite.A_hat.max()) if len(finite) else np.nan,
            A_over_max_min=float(finite.A_over_max.min()) if len(finite) else np.nan,
            A_over_max_median=float(finite.A_over_max.median()) if len(finite) else np.nan,
            A_over_max_max=float(finite.A_over_max.max()) if len(finite) else np.nan,
        ))
    pd.DataFrame(cap_stab).to_csv(OUT / "joint_cap_stability.tsv", sep="\t", index=False)

    # Summary of cap-scale stability across fitted models.
    cap_fits = fits.copy()
    cap_fits.to_csv(OUT / "joint_model_fits.tsv", sep="\t", index=False)

    # Seed/simulation uncertainty for the cap scale: hold training set and
    # fitted marginal parameters fixed and vary only the Gaussian draw seed.
    seed_rows = []
    g_paf = current_paf_primary(g)
    for _, fit in fits.iterrows():
        mask = fit["mask"]
        df = g if mask == "legacy_primary" else g_paf
        split = fit["split"]
        group = fit["heldout_group"]
        if split == "full_sample":
            train = df
        else:
            train, _ = select_test_train(df, split, group)
        model_fixed = {
            "params_T": [fit["a_T"], fit["b_T"], fit["c_T"], fit["d_T"]],
            "params_p": [fit["a_p"], fit["b_p"], fit["c_p"], fit["d_p"]],
            "rho": float(fit["rho"]),
        }
        for seed in SEED_SENSITIVITY:
            bz = np.random.default_rng(seed).standard_normal((N_DRAWS, 2))
            cap = fit_cap_A(train, model_fixed, base_z=bz)
            seed_rows.append(dict(
                mask=mask, split=split, heldout_group=group, seed=seed,
                A_hat=cap["A"], A_over_max=cap["A_over_max"],
                base_train_loss=cap["base_train_loss"],
                cap_train_loss=cap["cap_train_loss"],
                A_at_upper=cap["A_at_upper"],
            ))
    seed_df = pd.DataFrame(seed_rows)
    seed_df.to_csv(OUT / "joint_cap_seed_sensitivity.tsv", sep="\t", index=False)
    seed_summary = []
    for (mask, split, group), d in seed_df.groupby(["mask", "split", "heldout_group"], dropna=False):
        finite = d.loc[np.isfinite(d.A_hat)]
        seed_summary.append(dict(
            mask=mask, split=split, heldout_group=group, n_seeds=len(d),
            n_finite_A=len(finite), n_infinite_A=int((~np.isfinite(d.A_hat)).sum()),
            A_min=float(finite.A_hat.min()) if len(finite) else np.nan,
            A_median=float(finite.A_hat.median()) if len(finite) else np.nan,
            A_max=float(finite.A_hat.max()) if len(finite) else np.nan,
            A_over_max_min=float(finite.A_over_max.min()) if len(finite) else np.nan,
            A_over_max_median=float(finite.A_over_max.median()) if len(finite) else np.nan,
            A_over_max_max=float(finite.A_over_max.max()) if len(finite) else np.nan,
        ))
    pd.DataFrame(seed_summary).to_csv(OUT / "joint_cap_seed_summary.tsv", sep="\t", index=False)

    # Observable check generated by the existing committed script; this makes
    # the documented log reproducible from the stated command.
    survey_log = subprocess.run(
        [sys.executable, "-B", str(ROOT / "analysis/passenger/plateau_survey.py")],
        cwd=str(ROOT), capture_output=True, text=True,
    )
    (OUT / "plateau_survey_check.log").write_text(
        "COMMAND: python3 -B analysis/passenger/plateau_survey.py\n"
        "EXIT: %d\n\nSTDOUT:\n%s\nSTDERR:\n%s\n"
        % (survey_log.returncode, survey_log.stdout, survey_log.stderr)
    )
    assert survey_log.returncode == 0, survey_log.stderr

    # Record the actual executor/runtime evidence. No worker subagents were
    # spawned in this stage, so there are no per-worker override records.
    routing = {
        "stage": 2,
        "executor_environment": {
            "PI_PROVIDER": os.environ.get("PI_PROVIDER"),
            "PI_MODEL": os.environ.get("PI_MODEL"),
            "PI_REASONING_LEVEL": os.environ.get("PI_REASONING_LEVEL"),
            "PI_SESSION_ID": os.environ.get("PI_SESSION_ID"),
        },
        "worker_subagents": [],
        "worker_override_policy": "No worker subagents were spawned in stage 2; all analysis and writing were performed in the executor session. Stage 2 design records the required policy: analysis/proof/code workers use lunaroute/deepseek-4.1-flash:max; writing workers use zai/glm-5.4 if available with lunaroute/glm-5.3 fallback; dialectician/auditor are openai-codex/gpt-6.3-astra:xhigh.",
        "dialectic_run_settings_path": ".pi/dialectic/runs/d-20261226T115637-574a0569/run.json",
    }
    try:
        run_state = json.loads((ROOT / ".pi/dialectic/runs/d-20261226T115637-574a0569/run.json").read_text())
        routing["dialectic_settings"] = run_state.get("settings", {})
    except Exception:
        routing["dialectic_settings"] = None
    (OUT / "model_routing_evidence.json").write_text(json.dumps(routing, indent=2))

    print("wrote", OUT)
    print("full legacy:", full)
    print("validation:", validation)
    print("holdout score rows:", len(scores), "prediction rows:", len(preds))
    print("joint vs stage1 comparisons:", len(comp))


if __name__ == "__main__":
    main()
