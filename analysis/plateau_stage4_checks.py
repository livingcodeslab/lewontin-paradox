#!/usr/bin/env python3
"""Independent checks for Stage 4 decomposition, intervention and integration."""
from __future__ import annotations
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_stage4 as s4
import plateau_stage3 as s3
import plateau_target as s1
import plateau_joint as s2

OUT = s4.OUT


def direct_integral(muT, sigT, muP, sigP, rho, Q, component, tau):
    zq = (np.log10(Q) - muT) / sigT
    lo = max(-10.0, float(zq)); hi = 10.0
    def g_of_z(z):
        T = 10.0 ** (muT + sigT * z)
        ratio = Q / max(T, 1e-300)
        cm = muP + sigP * rho * z
        cs = sigP * np.sqrt(max(0.0, 1.0 - rho * rho))
        if component == "pi_ch":
            if ratio <= 0.0: return 1.0
            if ratio >= 1.0: return 0.0
            lp = np.log(ratio / (1.0 - ratio))
            return float(1.0 - ndtr((lp - cm) / cs))
        if component == "pi_co":
            th = 1.0 - ratio
            if th <= 0.0: return 0.0
            if th >= 1.0: return 1.0
            lp = np.log(th / (1.0 - th))
            return float(ndtr((lp - cm) / cs))
        raise ValueError(component)
    # locate the 0.5 transition inside the support
    a, b = lo, hi
    for _ in range(50):
        mid = 0.5 * (a + b)
        if g_of_z(mid) < 0.5:
            a = mid
        else:
            b = mid
    zm = 0.5 * (a + b)
    pts = [x for x in (lo, zm) if lo < x < hi] or None
    val = quad(lambda z: norm.pdf(z) * g_of_z(z), lo, hi,
               epsabs=1e-12, epsrel=1e-12, limit=500, points=pts)[0]
    # integrate below -10 is negligible (<1e-23)
    return float(val)


def main():
    val = json.loads((OUT / "stage4_validation.json").read_text())
    assert all(val["passes"].values()), val["passes"]
    assert val["min_prediction"] > 0.0 and val["min_quantile_step"] > 0.0

    decomp = pd.read_csv(OUT / "stage4_decomposition_terms.tsv", sep="\t")
    lhs = decomp["indicator"] - (1.0 - decomp["quantile"])
    err = np.max(np.abs(lhs - (decomp["term_conditional"] + decomp["term_residual"])))
    assert err <= 1e-12, err
    assert np.max(np.abs(decomp["identity_error"])) <= 1e-12

    integ = pd.read_csv(OUT / "stage4_integration_checks.tsv", sep="\t")
    assert integ["max_abs_error"].max() <= 1e-4, integ["max_abs_error"].max()

    pred = pd.read_csv(OUT / "stage4_predictions.tsv", sep="\t")
    # Ordered quantiles, non-negativity and component <= total.
    for keys, d in pred.groupby(["mask", "split", "heldout_group", "species", "model", "component"]):
        d = d.sort_values("quantile")
        arr = d.prediction.to_numpy(float)
        assert arr.min() > 0.0, (keys, arr.min())
        assert np.all(np.diff(arr) >= -1e-12), (keys, np.diff(arr).min())
    tq = pred[pred["component"] == "pi_total"][["mask", "split", "heldout_group", "species", "model", "quantile", "prediction"]]
    for comp in ("pi_ch", "pi_co"):
        cq = pred[pred["component"] == comp][["mask", "split", "heldout_group", "species", "model", "quantile", "prediction"]]
        m = cq.merge(tq, on=["mask", "split", "heldout_group", "species", "model", "quantile"], suffixes=("_c", "_t"), validate="one_to_one")
        assert np.max(m.prediction_c - m.prediction_t) <= 1e-12

    # Corrected total unchanged everywhere; corrected in-support unchanged.
    rec = pred[pred["model"].isin(["continuing_growth", "corrected"])]
    tp = rec[rec["component"] == "pi_total"].pivot_table(
        index=["mask", "split", "heldout_group", "species", "quantile"],
        columns="model", values="prediction").reset_index()
    assert np.max(np.abs(tp["corrected"] - tp["continuing_growth"])) <= 1e-12

    fits = pd.read_csv(ROOT / "analysis/plateau_joint/joint_model_fits.tsv", sep="\t")
    g = s1.load_primary(); gc = s2.current_paf_primary(g)
    in_support_map = {}
    for _, fit in fits[fits.split != "full_sample"].iterrows():
        df = g if fit["mask"] == "legacy_primary" else gc
        train, test = s2.select_test_train(df, fit["split"], fit["heldout_group"])
        xmax = float(np.max(np.log10(train.nc.to_numpy(dtype=float)) - 7.0))
        xt = np.log10(test.nc.to_numpy(dtype=float)) - 7.0
        for sp, flag in zip(test.species, xt <= xmax):
            in_support_map[(fit["mask"], fit["split"], fit["heldout_group"], sp)] = bool(flag)
    rec2 = pred[pred["model"].isin(["continuing_growth", "corrected"])].copy()
    rec2["in_support"] = [in_support_map[(r.mask, r.split, r.heldout_group, r.species)]
                          for r in rec2.itertuples(index=False)]
    ins = rec2[rec2["in_support"]]
    piv = ins.pivot_table(index=["mask", "split", "heldout_group", "species", "component", "quantile"],
                          columns="model", values="prediction").reset_index()
    assert np.max(np.abs(piv["corrected"] - piv["continuing_growth"])) <= 1e-12

    # Baseline reconciliation.
    br = pd.read_csv(OUT / "stage4_baseline_reconciliation.tsv", sep="\t")
    assert br["loss_abs_diff"].max() <= 1e-10
    assert br["coverage_abs_diff"].max() <= 1e-10

    # Paired-bootstrap regression checks against fold-level contrasts.
    pu = pd.read_csv(OUT / "stage4_paired_uncertainty.tsv", sep="\t")
    fs = pd.read_csv(OUT / "stage4_fold_scores.tsv", sep="\t")
    s6 = pd.read_csv(OUT / "stage4_six_quantile_fold_scores.tsv", sep="\t")
    n_zero_width = 0
    for _, row in pu.iterrows():
        mask, region, comp = row["mask"], row["region"], row["component"]
        qkey = str(row["quantile_key"])
        a, b, metric = row["model_a"], row["model_b"], row["metric"]
        col = "pinball_loss" if metric == "loss" else "coverage"
        if qkey == "six_quantile":
            dd = s6[(s6["mask"] == mask) & (s6["region"] == region) & (s6["component"] == comp)]
        else:
            dd = fs[(fs["mask"] == mask) & (fs["region"] == region) &
                    (fs["component"] == comp) & np.isclose(fs["quantile"], float(qkey))]
        da = dd[dd["model"] == a].set_index(["split", "heldout_group"])[col]
        db = dd[dd["model"] == b].set_index(["split", "heldout_group"])[col]
        common = da.index.intersection(db.index)
        assert len(common) == int(row["n_folds"]), (mask, region, comp, qkey, len(common), row["n_folds"])
        diff = (da.loc[common] - db.loc[common]).to_numpy(float)
        if row["aggregation"] == "equal_fold_mean":
            point = float(np.mean(diff))
            assert abs(point - float(row["point_diff"])) <= 1e-12, (mask, region, comp, qkey, a, b, metric, point, row["point_diff"])
            if row["ci_high"] - row["ci_low"] <= 1e-15 and np.nanstd(diff) > 1e-15:
                raise AssertionError(("zero_width_nonconstant_equal_fold", mask, region, comp, qkey, a, b, metric))
            if row["ci_high"] - row["ci_low"] <= 1e-15:
                n_zero_width += 1
        else:
            w = dd[dd["model"] == a].set_index(["split", "heldout_group"])["n"]
            w = w.loc[common].to_numpy(float)
            point = float(np.average(diff, weights=w))
            assert abs(point - float(row["point_diff"])) <= 1e-12, (mask, region, comp, qkey, a, b, metric, point, row["point_diff"])

    # Decision-rule qualification and strict-loss fields.
    dec = json.loads((OUT / "stage4_decision.json").read_text())
    assert "strict_overall" in dec and dec["overall"] == "negative"
    ev = pd.read_csv(OUT / "stage4_decision_evaluation.tsv", sep="\t")
    assert "pi_co_any_loss_improvement" in ev.columns
    assert "strict_calibration_loss_pass" in ev.columns
    assert dec["strict_overall"] == "negative"

    # Inner split support and recomputation of one slope.
    inspl = pd.read_csv(OUT / "stage4_inner_splits.tsv", sep="\t")
    assert np.all(inspl.inner_train_n + inspl.inner_forward_n == inspl.outer_n)
    row = inspl[(inspl["mask"] == "legacy_primary") &
                (inspl["split"] == "census_holdout") &
                (inspl["heldout_group"] == "nc_ge_1e7")].iloc[0]
    train, _ = s2.select_test_train(g, "census_holdout", "nc_ge_1e7")
    rr = s4.estimate_inner_slope(train.reset_index(drop=True))
    assert abs(rr["gamma"] - float(row["gamma"])) <= 1e-10

    # Independent SciPy integration checks on representative observed forecasts.
    chosen = [
        ("legacy_primary", "census_holdout", "nc_ge_1e7", "Electrona antarctica (ray-finned fishes)"),
        ("current_paf_matched", "census_holdout", "nc_ge_1e7", "Electrona antarctica (ray-finned fishes)"),
    ]
    check_rows = []
    for mask, split, group, sp in chosen:
        fit = fits[(fits["mask"] == mask) & (fits["split"] == split) &
                   (fits["heldout_group"] == group)].iloc[0]
        par = s4.params_from_fit(fit)
        df = g if mask == "legacy_primary" else gc
        train, test = s2.select_test_train(df, split, group)
        recsp = test[test.species == sp].iloc[0]
        x = np.array([np.log10(recsp.nc) - 7.0])
        xmax = float(np.max(np.log10(train.nc.to_numpy(dtype=float)) - 7.0))
        muT, sigT = s3.mu_sig(x, par["params_T"])
        muP, sigP = s3.mu_sig(x, par["params_p"])
        for model in ("continuing_growth", "held_T"):
            st = sigT.copy()
            if model == "held_T":
                st = np.where(x > xmax, np.exp(par["params_T"][2] + par["params_T"][3] * xmax), sigT)
            mp = muP.copy()
            for comp in ("pi_ch", "pi_co"):
                for tau in (0.90, 0.95):
                    sub = pred[(pred["mask"] == mask) & (pred["split"] == split) &
                               (pred["heldout_group"] == group) & (pred["species"] == sp) &
                               (pred["model"] == model) & (pred["component"] == comp) &
                               (np.isclose(pred["quantile"], tau))]
                    Q = float(sub.prediction.iloc[0])
                    val_direct = direct_integral(float(muT[0]), float(st[0]), float(mp[0]),
                                                 float(sigP[0]), float(par["rho"]), Q, comp, tau)
                    check_rows.append(dict(mask=mask, model=model, species=sp,
                                           component=comp, quantile=tau,
                                           direct_integral=val_direct,
                                           nominal_exceedance=1.0 - tau,
                                           abs_error=abs(val_direct - (1.0 - tau))))
    chk = pd.DataFrame(check_rows)
    chk.to_csv(OUT / "stage4_direct_integration_checks.tsv", sep="\t", index=False)
    assert chk.abs_error.max() <= 1e-5, chk.abs_error.max()

    print("stage4 checks PASS", chk.abs_error.max(), "equal_fold_zero_width_rows", n_zero_width)
    print(chk.to_string(index=False))


if __name__ == "__main__":
    main()
