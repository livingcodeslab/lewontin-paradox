#!/usr/bin/env python3
"""Independent checks for Stage 1 v5 effective-sampling outputs."""
from __future__ import annotations
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_target as s1
import plateau_joint as s2
import plateau_effective_sampling as ses

OUT = ROOT / "analysis" / "plateau_effective_sampling"
COLS = ["seq", "start", "end", "aligned", "AT", "CG", "AG", "CT", "AC", "GT",
        "cpg", "cpgAT", "cpgCG"]
MIS = ["AT", "CG", "AG", "CT", "AC", "GT"]
LAGS = list(range(1, 21))
LAG_RANGES = (5, 10, 20)


def _core(path):
    d = pd.read_csv(path, sep="\t", header=None, names=COLS)
    if len(d) and str(d.iloc[0, 0]) == "seq":
        d = d.iloc[1:].copy()
    for c in ["start", "aligned"] + MIS:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["mm"] = d[MIS].fillna(0).sum(axis=1)
    d["dens"] = d["mm"] / np.maximum(1.0, d["aligned"])
    good = d["aligned"] > 10000
    d0 = float(np.median(d.loc[good, "dens"]))
    core = d.loc[d["dens"] <= 2.0 * d0].copy()
    core = core[core["aligned"] > 0].copy()
    core["bin"] = np.floor(core["start"].to_numpy(float) / 1e6).astype(np.int64)
    a = core.groupby(["seq", "bin"], as_index=False)[["aligned", "mm"]].sum()
    a = a[a["aligned"] > 0].copy()
    return a


def _raw_and_core(path):
    d = pd.read_csv(path, sep="\t", header=None, names=COLS)
    if len(d) and str(d.iloc[0, 0]) == "seq":
        d = d.iloc[1:].copy()
    for c in ["start", "aligned"] + MIS:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["mm"] = d[MIS].fillna(0).sum(axis=1)
    d["seq"] = d["seq"].astype(str)
    d["dens"] = d["mm"] / np.maximum(1.0, d["aligned"])
    good = d["aligned"] > 10000
    d0 = float(np.median(d.loc[good, "dens"]))
    core = d.loc[d["dens"] <= 2.0 * d0].copy()
    core = core[core["aligned"] > 0].copy()
    return d, core


def independent_mask_reest(path, block_mb=10):
    raw, core = _raw_and_core(path)
    raw["block"] = np.floor(raw["start"].to_numpy(float) / (block_mb * 1e6)).astype(np.int64)
    core["block"] = np.floor(core["start"].to_numpy(float) / (block_mb * 1e6)).astype(np.int64)
    p0 = float(core["mm"].sum() / core["aligned"].sum())
    # fixed-mask block jackknife
    b = core.groupby(["seq", "block"], as_index=False)[["aligned", "mm"]].sum()
    B = len(b)
    if B < 2:
        fixed_se = np.nan
    else:
        tot_al = float(core["aligned"].sum()); tot_mm = float(core["mm"].sum())
        p_minus = (tot_mm - b["mm"].to_numpy(float)) / np.maximum(tot_al - b["aligned"].to_numpy(float), 1e-300)
        var_j = (B - 1) / B * float(np.sum((p_minus - p_minus.mean()) ** 2))
        fixed_se = float(np.sqrt(max(0.0, var_j)))
    blocks = sorted(set(zip(core["seq"].astype(str), core["block"].astype(int))))
    seq_arr = raw["seq"].astype(str).to_numpy()
    blk_arr = raw["block"].to_numpy()
    aligned = raw["aligned"].to_numpy(float)
    mm = raw["mm"].to_numpy(float)
    dens = mm / np.maximum(1.0, aligned)
    good = aligned > 10000
    vals = []
    for seq, blk in blocks:
        keep = ~((seq_arr == seq) & (blk_arr == blk))
        good_rem = keep & good
        if not np.any(good_rem):
            vals.append(np.nan); continue
        d0 = float(np.median(dens[good_rem]))
        sel = keep & np.isfinite(dens) & (dens <= 2.0 * d0) & (aligned > 0)
        den = float(aligned[sel].sum())
        vals.append(float(mm[sel].sum() / den) if den > 0 else np.nan)
    vals = np.asarray(vals, float); vals = vals[np.isfinite(vals)]
    var_r = ((len(vals) - 1) / len(vals) *
             float(np.sum((vals - vals.mean()) ** 2))) if len(vals) >= 2 else np.nan
    reest_se = float(np.sqrt(max(0.0, var_r))) if np.isfinite(var_r) else np.nan
    return dict(p0=p0, B=B, fixed_se=fixed_se,
                fixed_relative=fixed_se / p0 if np.isfinite(fixed_se) else np.nan,
                mask_reest_se=reest_se,
                mask_reest_relative=reest_se / p0 if np.isfinite(reest_se) else np.nan,
                mask_reest_factor=(reest_se / fixed_se) if fixed_se > 0 else np.nan)


def _cal_stats(df, low_mask, high_mask):
    x = np.log10(df["nc"].to_numpy(float))
    y = np.log10(df["pi_total"].to_numpy(float))
    low_mask = np.asarray(low_mask, bool); high_mask = np.asarray(high_mask, bool)
    X = np.column_stack([np.ones(low_mask.sum()), x[low_mask]])
    b = np.linalg.lstsq(X, y[low_mask], rcond=None)[0]
    lo_res = y[low_mask] - X @ b
    hi_res = y[high_mask] - (b[0] + b[1] * x[high_mask])
    s_lo = float(np.std(lo_res, ddof=1)); s_hi = float(np.std(hi_res, ddof=1))
    dfree = int(high_mask.sum()) - 1
    from scipy.stats import chi2
    p = float(chi2.cdf(dfree * s_hi * s_hi / (s_lo * s_lo), dfree))
    req = float(s_hi * np.sqrt(dfree / chi2.ppf(0.05, dfree)))
    return dict(n_low=int(low_mask.sum()), n_high=int(high_mask.sum()),
                slope_logNc=float(b[1]), intercept=float(b[0]),
                low_resid_sd=s_lo, high_resid_sd=s_hi,
                p_le_empirical_trend=p, required_sigma_alpha05=req,
                raw_high_sd=float(np.std(y[high_mask], ddof=1)))


def independent_direction_stats(path):
    a = _core(path)
    n_bins = len(a)
    total = float(a["aligned"].sum())
    p = float(a["mm"].sum() / total) if total > 0 else np.nan
    h = a["mm"].to_numpy(float) / a["aligned"].to_numpy(float)
    w = a["aligned"].to_numpy(float) / total
    var_w = float(np.sum(w * (h - p) ** 2))
    ind_var = float(np.sum((w * (h - p)) ** 2))
    a = a.copy()
    a["h"] = h
    a["w"] = w
    pcs, pwx = {}, {}
    for l in LAGS:
        right = a[["seq", "bin", "h", "w"]].copy()
        right["bin"] -= l
        m = a.merge(right, on=["seq", "bin"], suffixes=("_i", "_j"))
        pcs[l] = len(m)
        pwx[l] = (float(np.sum(m["w_i"] * m["w_j"] *
                               (m["h_i"] - p) * (m["h_j"] - p)))
                  if len(m) else 0.0)
    sup = [l for l in range(1, 11) if pcs[l] >= 20]
    ok = (len(sup) >= 5 and pcs[1] / max(n_bins, 1) >= 0.20)
    out = dict(pi_core=p, n_bins=n_bins, var_w=var_w, ind_var=ind_var,
               n_supported=len(sup), support_ok=ok,
               lag1_pair_fraction=pcs[1] / max(n_bins, 1),
               pair_counts=pcs)
    for L in LAG_RANGES:
        if not ok or var_w <= 0 or ind_var <= 0:
            out[f"deff_L{L}"] = out[f"b_eff_L{L}"] = out[f"var_hac_L{L}"] = np.nan
            continue
        hac = ind_var + 2.0 * sum(
            (1.0 - l / (L + 1.0)) * pwx[l] for l in range(1, L + 1))
        out[f"var_hac_L{L}"] = hac
        out[f"deff_L{L}"] = hac / ind_var
        out[f"b_eff_L{L}"] = min(float(n_bins), var_w / hac) if hac > 0 else np.nan
    out["deff"] = out["deff_L10"]
    out["b_eff"] = out["b_eff_L10"]
    return out


def independent_psd_min(path, L=10):
    a = _core(path)
    if len(a) == 0:
        return np.nan, 0
    counts = a.groupby("seq").size()
    seq = counts.idxmax()
    q = a[a["seq"] == seq].sort_values("bin")
    bins = q["bin"].to_numpy(float)
    w = q["aligned"].to_numpy(float) / float(a["aligned"].sum())
    diff = np.abs(bins[:, None] - bins[None, :])
    kern = np.where(diff <= L, 1.0 - diff / (L + 1.0), 0.0)
    K = kern * np.outer(w, w)
    eig = np.linalg.eigvalsh(K)
    return float(eig.min()), int(len(q))


def main():
    val = json.loads((OUT / "stage1_validation.json").read_text())
    assert all(val["passes"].values()), val["passes"]
    g = s1.load_primary()
    gc = s2.current_paf_primary(g)
    cur = pd.read_csv(ROOT / "results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv", sep="\t")
    # Rebuild corrected current covariates independently from the summary.
    cur_cols = [c for c in cur.columns if c != "species"]
    gc_corr = gc.drop(columns=[c for c in cur_cols if c in gc.columns]).merge(
        cur, on="species", how="left", validate="one_to_one")
    gc_corr["pi_total"] = gc_corr["pi_core"]
    gc_corr["pi_co"] = gc_corr["pi_core"] / (1.0 + gc_corr["ratio_core"])
    gc_corr["pi_ch"] = gc_corr["pi_total"] - gc_corr["pi_co"]
    frames = {"legacy_primary": g, "current_paf_matched": gc_corr}
    legacy_dir = Path(os.environ.get("VGP_LEGACY_WINDOWS", str(ROOT / "results/vgp500/v1/windowed_1mb")))
    current_dir = Path(os.environ.get("VGP_CURRENT_WINDOWS", str(ROOT / "results/vgp500/v1/tract_work/windows")))
    override_reads = []
    def resolve_window(mask, stored):
        base = legacy_dir if mask == "legacy_primary" else current_dir
        p = base / Path(str(stored)).name
        if p.exists():
            override_reads.append((mask, str(p), str(base)))
            return p
        return Path(str(stored))
    # Concentration summaries, including both absolute and log metrics.
    conc = pd.read_csv(OUT / "stage1_concentration_summary.tsv", sep="\t")
    assert len(conc) == 20
    for _, r in conc.iterrows():
        df = frames[r["mask"]]
        lo = float(r["low"]); hi = float(r["high"])
        sel = df.nc.to_numpy(float) >= lo
        if r["group_type"] == "bin" and np.isfinite(hi):
            sel &= df.nc.to_numpy(float) < hi
        sub = df.loc[sel]
        assert len(sub) == int(r["n"])
        assert abs(np.std(np.log10(sub.pi_total.to_numpy(float)), ddof=1) - float(r["log10_sd"])) < 1e-12
        assert abs(np.std(sub.pi_total.to_numpy(float), ddof=1) - float(r["pi_sd"])) < 1e-15
        assert abs(np.std(sub.pi_total.to_numpy(float), ddof=1) / np.mean(sub.pi_total.to_numpy(float)) - float(r["pi_cv"])) < 1e-12
    # Direction/core/primary reconstruction, pair grouping and PSD bounds.
    prec = pd.read_csv(OUT / "stage1_window_precision.tsv", sep="\t")
    drow = pd.read_csv(OUT / "stage1_window_direction_precision.tsv", sep="\t")
    pairs = pd.read_csv(OUT / "stage1_window_pair_precision.tsv", sep="\t")
    assert len(prec) == len(g) + len(gc)
    assert prec["reconstructed_abs_error"].max() <= 1e-10
    assert prec["precision_status"].isin(["ok", "partial_spatial_support"]).all()
    assert int((drow["spatial_status"] == "no_core_windows").sum()) == 10
    finite = drow.loc[drow["b_eff"].notna()]
    assert np.all(finite["spatial_status"] == "ok")
    assert np.all(finite["b_eff"] <= finite["n_core_windows_used"] + 1e-12)
    assert np.all(finite["b_eff"] > 0) and np.all(finite["deff"] > 0)
    # High-census status counts and fast independent recomputation at all L.
    hc = pd.read_csv(OUT / "stage1_high_census_taxa.tsv", sep="\t")
    assert len(hc) == 18
    assert hc["precision_status"].isin(["ok", "partial_spatial_support"]).all()
    assert int((hc["precision_status"] == "ok").sum()) == 4
    assert int((hc["precision_status"] == "partial_spatial_support").sum()) == 14
    assert hc["deff_min"].min() > 1.0 and hc["b_eff_min"].min() > 0
    high_keys = set(zip(hc["mask"], hc["species"]))
    hd = drow[drow.apply(lambda r: (r["mask"], r["species"]) in high_keys, axis=1) &
              (drow["spatial_status"] == "ok")].copy()
    assert len(hd) == 22
    lag_rows = pd.read_csv(OUT / "stage1_window_lag_sensitivity.tsv", sep="\t")
    assert len(lag_rows) == 3 * len(drow)
    rechecked = 0
    ind_psd = {}
    for _, dr in hd.iterrows():
        wfile = resolve_window(dr["mask"], dr["window_file"])
        st = independent_direction_stats(wfile)
        assert st["support_ok"]
        assert abs(st["pi_core"] - float(dr["pi_core_dir"])) <= 1e-13
        assert st["n_bins"] == int(dr["n_core_bins_used"])
        assert abs(st["var_w"] - float(dr["var_w"])) <= 1e-13
        assert st["n_supported"] == int(dr["n_supported_lags"])
        for L in LAG_RANGES:
            assert abs(st[f"var_hac_L{L}"] - float(dr[f"var_hac_L{L}"])) <= 1e-14
            assert abs(st[f"deff_L{L}"] - float(dr[f"deff_L{L}"])) <= 1e-9
            assert abs(st[f"b_eff_L{L}"] - float(dr[f"b_eff_L{L}"])) <= 1e-7
            assert st[f"var_hac_L{L}"] >= 0
            assert st[f"deff_L{L}"] > 0 and st[f"b_eff_L{L}"] > 0
        lr = lag_rows[(lag_rows["mask"] == dr["mask"]) &
                      (lag_rows["species"] == dr["species"]) &
                      (lag_rows["window_file"] == dr["window_file"])]
        assert set(lr["lag_max_mb"]) == set(LAG_RANGES)
        for L in LAG_RANGES:
            q = lr[lr["lag_max_mb"] == L].iloc[0]
            assert abs(float(q["deff"]) - float(dr[f"deff_L{L}"])) <= 1e-12
            assert float(q["deff"]) > 0
        eig, n_eig = independent_psd_min(wfile, 10)
        assert eig >= -1e-10 and n_eig > 0
        ind_psd[(dr["mask"], dr["species"], Path(str(dr["window_file"])).name)] = (eig, n_eig)
        rechecked += 1
    assert rechecked == 22
    # PSD check on largest core sequence of every supported high direction.
    psd = pd.read_csv(OUT / "stage1_spatial_psd_checks.tsv", sep="\t")
    assert len(psd) == 22 and psd["psd_pass"].all()
    assert psd["psd_min_eigen"].min() >= -1e-10
    for _, pr in psd.iterrows():
        key = (pr["mask"], pr["species"], Path(str(pr["window_file"])).name)
        assert key in ind_psd
        assert abs(float(pr["psd_min_eigen"]) - ind_psd[key][0]) <= 1e-10
        assert int(pr["n_bins_largest"]) == ind_psd[key][1]
    # Independently recompute PSD for both Scomber scombrus directions.
    for _, dr in hd[hd["species"].str.startswith("Scomber scombrus")].iterrows():
        eig, n = independent_psd_min(resolve_window(dr["mask"], dr["window_file"]), 10)
        assert eig >= -1e-10 and n > 0
    # Multiple assembly pairs: separate pair and reciprocal-direction components.
    assert (prec["n_pairs"] > 1).sum() == 9
    assert prec.loc[prec["n_pairs"] > 1, "species"].nunique() == 7
    for _, pr in prec[prec["n_pairs"] > 1].iterrows():
        subp = pairs[(pairs["mask"] == pr["mask"]) & (pairs["species"] == pr["species"])]
        assert len(subp) == int(pr["n_pairs"])
        # pair means reproduce species overall mean (weighted by direction counts)
        all_dirs = drow[(drow["mask"] == pr["mask"]) & (drow["species"] == pr["species"]) &
                        np.isfinite(drow["pi_core_dir"])]
        assert len(all_dirs) == int(pr["n_directions_estimable"])
        bvar = float(np.var(subp["pair_pi_total"].to_numpy(float), ddof=1))
        assert abs(bvar - float(pr["between_pair_se_component"]) ** 2) <= 1e-14
        # within-pair reciprocal half-range max reproduces direction component
        dvar = float(subp["within_pair_direction_var"].max())
        assert abs(np.sqrt(dvar) - float(pr["direction_se_component"])) <= 1e-14
    # Full-support high-census precision; measurement table includes open bins.
    assert hc["b_eff_min"].notna().all()
    mv = pd.read_csv(OUT / "stage1_measurement_variance.tsv", sep="\t")
    assert len(mv) == len(conc)
    assert mv["label"].str.contains("inf").any()
    assert "mean_measurement_var_partial_between_pair" in mv.columns
    hc_group = mv[(mv["group_type"] == "cumulative") &
                  (mv["label"].isin(["Nc>=1e+09", "Nc>=1e+10"]))]
    assert (hc_group["full_precision_coverage"] < 0.70).all()
    assert hc_group["latent_between_species_sd_full"].isna().all()
    assert (hc_group["any_precision_coverage"] == 1.0).all()
    # Current-mask covariate audit and corrected precision-scaling models.
    audit = pd.read_csv(OUT / "stage1_current_covariate_audit.tsv", sep="\t")
    assert len(audit) == len(gc_corr)
    assert int(audit["complete_case_precision_ok"].sum()) == 156
    assert bool(audit.loc[audit["complete_case_precision_ok"], "diff_any"].all())
    for c in ["aligned", "ratio_core", "ts_core", "n_win", "f_core", "f_fringe", "f_junk"]:
        assert audit[f"current_{c}_matches_summary"].all()
        assert np.allclose(audit[f"current_{c}"].to_numpy(float),
                           cur.set_index("species").loc[audit["species"], c].to_numpy(float),
                           equal_nan=True, rtol=0, atol=1e-15)
    ps = pd.read_csv(OUT / "stage1_precision_scaling.tsv", sep="\t")
    assert len(ps) == 12
    assert set(ps["model"]) == {
        "census", "census+genome_length_proxy+mass+clade",
        "census+genome_length_proxy+mass+clade+mut_spectrum"}
    # Recompute current extended relative-SE model from corrected summary.
    spc = prec[(prec["mask"] == "current_paf_matched") &
               (prec["precision_status"] == "ok")][["species", "relative_se_total"]]
    dd = gc_corr.merge(spc, on="species").dropna(
        subset=["relative_se_total", "aligned", "ratio_core", "ts_core", "mass_g"]).copy()
    assert len(dd) == 156
    dd["resp"] = np.log10(dd["relative_se_total"])
    parts = [pd.DataFrame({"const": np.ones(len(dd)),
                           "logNc": np.log10(dd["nc"].to_numpy(float))})]
    parts.append(pd.DataFrame({"logAligned": np.log10(dd["aligned"].to_numpy(float)),
                               "logMass": np.log10(dd["mass_g"].to_numpy(float)),
                               "ratio_core": dd["ratio_core"].to_numpy(float),
                               "ts_core": dd["ts_core"].to_numpy(float)}))
    parts.append(pd.get_dummies(dd["clade"], prefix="clade", drop_first=True,
                                dtype=float).reset_index(drop=True))
    X = pd.concat(parts, axis=1)
    beta = np.linalg.lstsq(X.to_numpy(float), dd["resp"].to_numpy(float), rcond=None)[0]
    row = ps[(ps["mask"] == "current_paf_matched") &
             (ps["response"] == "log10_relative_se_total") &
             (ps["model"] == "census+genome_length_proxy+mass+clade+mut_spectrum")].iloc[0]
    coefs = json.loads(row["coefficients_json"])
    assert len(dd) == int(row["n"])
    assert abs(coefs["logAligned"] - beta[list(X.columns).index("logAligned")]) <= 1e-10
    assert abs(coefs["logNc"] - beta[list(X.columns).index("logNc")]) <= 1e-10
    # Independently recompute census-only effective-count R2 from source data.
    for mask in ("legacy_primary", "current_paf_matched"):
        spm = prec[(prec["mask"] == mask) & (prec["precision_status"] == "ok")][["species", "b_eff_min"]]
        dd = frames[mask].merge(spm, on="species", how="inner")
        dd = dd[dd["b_eff_min"].notna()]
        x = np.log10(dd["nc"].to_numpy(float)); y = np.log10(dd["b_eff_min"].to_numpy(float))
        X = np.column_stack([np.ones(len(x)), x])
        beta = np.linalg.lstsq(X, y, rcond=None)[0]
        pred = X @ beta
        r2 = 1.0 - float(np.sum((y - pred) ** 2)) / float(np.sum((y - y.mean()) ** 2))
        row = ps[(ps["mask"] == mask) & (ps["response"] == "log10_b_eff_min") &
                 (ps["model"] == "census")].iloc[0]
        assert int(row["n"]) == len(dd)
        assert abs(float(row["r2"]) - r2) <= 1e-10
    # Empirical trend null, Gaussian sensitivity, bootstrap intervals reconstructed independently.
    nl = pd.read_csv(OUT / "stage1_null_concentration.tsv", sep="\t")
    assert len(nl) == 4 and nl["p_le_empirical_trend"].between(0, 1).all()
    assert nl[[c for c in nl.columns if c.startswith("p_gaussian_sigma_")]].apply(
        lambda s: s.between(0, 1).all()).all()
    assert (nl["residual_bootstrap_trend"] ==
            "lower_census_trend_refit_each_resample").all()
    rng_b = np.random.default_rng(20261233); B_boot = 2000
    for mask, df in (("legacy_primary", frames["legacy_primary"]),
                     ("current_paf_matched", frames["current_paf_matched"])):
        nc = df["nc"].to_numpy(float); x = np.log10(nc); y = np.log10(df["pi_total"].to_numpy(float))
        low_sel = (nc >= 1e7) & (nc < 1e9); low_x = x[low_sel]; low_y = y[low_sel]
        Xl = np.column_stack([np.ones(len(low_x)), low_x])
        beta_l = np.linalg.lstsq(Xl, low_y, rcond=None)[0]
        low_res = low_y - Xl @ beta_l
        for glabel, sel in (("Nc>=1e9", nc >= 1e9), ("Nc>=1e10", nc >= 1e10)):
            hx = x[sel]; hy = y[sel]; n_hi = len(hy)
            res_high = hy - (beta_l[0] + beta_l[1] * hx)
            idx_h = rng_b.integers(0, n_hi, (B_boot, n_hi))
            idx_l = rng_b.integers(0, len(low_y), (B_boot, len(low_y)))
            rres_fixed = (np.var(res_high[idx_h], axis=1, ddof=1) /
                          np.var(low_res[idx_l], axis=1, ddof=1))
            rres_refit = np.empty(B_boot)
            Xh = np.column_stack([np.ones(n_hi), hx])
            for b in range(B_boot):
                xb = low_x[idx_l[b]]; yb = low_y[idx_l[b]]
                Xb = np.column_stack([np.ones(len(xb)), xb])
                bb = np.linalg.lstsq(Xb, yb, rcond=None)[0]
                lrb = yb - Xb @ bb
                hrb = hy[idx_h[b]] - (bb[0] + bb[1] * hx[idx_h[b]])
                rres_refit[b] = np.var(hrb, ddof=1) / np.var(lrb, ddof=1)
            row = nl[(nl["mask"] == mask) & (nl["group"] == glabel)].iloc[0]
            assert abs(float(row["var_ratio_residual_ci_low"]) -
                       float(np.nanquantile(rres_refit, 0.025))) <= 1e-10
            assert abs(float(row["var_ratio_residual_ci_high"]) -
                       float(np.nanquantile(rres_refit, 0.975))) <= 1e-10
            assert abs(float(row["var_ratio_residual_ci_low_trend_fixed"]) -
                       float(np.nanquantile(rres_fixed, 0.025))) <= 1e-10
            assert abs(float(row["var_ratio_residual_ci_high_trend_fixed"]) -
                       float(np.nanquantile(rres_fixed, 0.975))) <= 1e-10
    # Production bootstrap validator must reject infinite bounds.
    assert ses._null_bootstrap_valid(nl) is True
    nl_inf = nl.copy(); nl_inf.loc[0, "var_ratio_residual_ci_high"] = np.inf
    assert ses._null_bootstrap_valid(nl_inf) is False
    nl_inf2 = nl.copy(); nl_inf2.loc[0, "var_ratio_residual_ci_high_trend_fixed"] = np.inf
    assert ses._null_bootstrap_valid(nl_inf2) is False
    nl_raw_inf = nl.copy(); nl_raw_inf.loc[0, "var_ratio_raw_ci_high"] = np.inf
    assert ses._null_bootstrap_valid(nl_raw_inf) is False
    nl_raw_missing = nl.drop(columns=["var_ratio_raw_ci_low"])
    assert ses._null_bootstrap_valid(nl_raw_missing) is False
    nl_raw_rev = nl.copy(); nl_raw_rev.loc[0, "var_ratio_raw_ci_low"] = (
        float(nl_raw_rev.loc[0, "var_ratio_raw_ci_high"]) + 1.0)
    assert ses._null_bootstrap_valid(nl_raw_rev) is False
    for paircols in [("var_ratio_raw_ci_low", "var_ratio_raw_ci_high"),
                     ("var_ratio_residual_ci_low", "var_ratio_residual_ci_high"),
                     ("var_ratio_residual_ci_low_trend_fixed", "var_ratio_residual_ci_high_trend_fixed")]:
        for lo, hi in [(0.0, 1.0), (-2.0, -1.0), (1.0, 0.0)]:
            bad = nl.copy(); bad.loc[0, paircols[0]] = lo; bad.loc[0, paircols[1]] = hi
            assert ses._null_bootstrap_valid(bad) is False
    # Undefined/nonpositive shifted-null upper-edge calibration must be unavailable.
    low_vals = ([1e-3, 1.0] * 5) * 10
    synth_frames = {}
    for m in ("legacy_primary", "current_paf_matched"):
        nc = ([1e9] * 9) + ([1e7] * len(low_vals))
        pi = ([0.01] * 9) + low_vals
        synth_frames[m] = pd.DataFrame(dict(species=[f"sp{i}" for i in range(len(nc))],
                                            nc=nc, pi_total=pi))
    ue_bad, up_bad = ses._upper_edge_sensitivity(synth_frames)
    assert (ue_bad["calibration_valid"] == False).all()
    assert (ue_bad["passes_criterion"] == False).all()
    assert ue_bad["calibrated_p_value"].isna().all()
    assert ses._upper_edge_supported(ue_bad) is False
    assert ses._upper_edge_consistency(ue_bad) is False
    ue_other = pd.DataFrame([dict(mask="legacy_primary", passes_criterion=True),
                             dict(mask="current_paf_matched", passes_criterion=True)])
    good_comp_syn = {"legacy_primary": 0.01, "current_paf_matched": 0.01}
    good_cov_syn = {"legacy_primary": 0.6, "current_paf_matched": 0.6}
    good_neg_syn = {"legacy_primary": 0.0, "current_paf_matched": 0.0}
    dec_bad_ue = ses._finite_range_decision(good_comp_syn, good_comp_syn, good_cov_syn, good_neg_syn, ue_bad)
    assert dec_bad_ue["persist_ok"] is False
    assert dec_bad_ue["upper_ok"] is False
    # Phylogenetic sensitivity and high-census PIC.
    psel = pd.read_csv(OUT / "stage1_phylogeny_sensitivity.tsv", sep="\t")
    ppic = pd.read_csv(OUT / "stage1_phylogeny_high_pic.tsv", sep="\t")
    assert len(psel) == 4 and len(ppic) == 2
    assert (psel["n_high"] == 9).all() and (ppic["n_high_taxa"] == 9).all()
    assert (psel["resid_type"] == "response").all()
    assert psel["note"].str.contains("order-invariant response residual").all()
    assert psel["lambda"].between(0, 1).all()
    assert psel[["low_resid_sd", "high_resid_sd", "high_to_low_sd_ratio"]].notna().all().all()
    assert (ppic["n_contrasts"] == 8).all()
    assert (ppic["pic_method"] == "named trait vectors matched to tree tip order").all()
    assert ppic["note"].str.contains("named vectors aligned to tree tips").all()
    assert ppic["note"].str.contains("not calibrated neutral null").all()
    assert ppic[["pic_slope_logNc", "pic_resid_sd"]].notna().all().all()
    # Independently regress exported PIC contrasts to verify slopes/residual SDs.
    con = pd.read_csv(OUT / "stage1_phylogeny_high_contrasts.tsv", sep="\t")
    for _, pr in ppic.iterrows():
        sub = con[con["mask"] == pr["mask"]]
        px = sub["px"].to_numpy(float); py = sub["py"].to_numpy(float)
        slope = float(np.sum(px * py) / np.sum(px * px))
        resid = py - slope * px
        assert abs(slope - float(pr["pic_slope_logNc"])) <= 1e-10
        assert abs(float(np.std(resid, ddof=1)) - float(pr["pic_resid_sd"])) <= 1e-10
    # Explicit input-row reversal test: PGLS response-residual summaries and
    # PIC slopes must be invariant to row order.
    tree_path = ROOT / "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
    inp = pd.read_csv(OUT / "stage1_phylogeny_input.tsv", sep="\t")
    with tempfile.TemporaryDirectory() as td:
        rev_in = Path(td) / "rev_input.tsv"
        rev_sens = Path(td) / "rev_sens.tsv"
        rev_pic = Path(td) / "rev_pic.tsv"
        rev_con = Path(td) / "rev_contrasts.tsv"
        inp.iloc[::-1].to_csv(rev_in, sep="\t", index=False)
        subprocess.run(
            ["Rscript", "--vanilla", str(ROOT / "analysis" / "plateau_effective_phylogeny.R"),
             str(rev_in), str(tree_path), str(rev_sens), str(rev_pic), str(rev_con)],
            check=True, cwd=str(ROOT))
        psr = pd.read_csv(rev_sens, sep="\t").sort_values(["mask", "model"]).reset_index(drop=True)
        ppr = pd.read_csv(rev_pic, sep="\t").sort_values("mask").reset_index(drop=True)
    ps0 = psel.sort_values(["mask", "model"]).reset_index(drop=True)
    pp0 = ppic.sort_values("mask").reset_index(drop=True)
    for c in ["lambda", "slope_logNc", "se_logNc", "slope_logMass", "se_logMass",
              "low_resid_sd", "high_resid_sd", "high_to_low_sd_ratio"]:
        assert np.allclose(ps0[c].to_numpy(float), psr[c].to_numpy(float),
                           equal_nan=True, rtol=0, atol=1e-10), c
    for c in ["raw_log10_sd", "raw_slope_logNc", "pic_slope_logNc",
              "pic_slope_se", "pic_resid_sd", "pic_r_squared"]:
        assert np.allclose(pp0[c].to_numpy(float), ppr[c].to_numpy(float),
                           equal_nan=True, rtol=0, atol=1e-10), c
    assert (pp0["high_taxa"].to_numpy() == ppr["high_taxa"].to_numpy()).all()
    # Clade/covariate diagnostics and rejection scope.
    cl = pd.read_csv(OUT / "stage1_clade_sensitivity.tsv", sep="\t")
    assert len(cl) >= 8 and cl["log10_sd"].notna().sum() >= 6
    cv = pd.read_csv(OUT / "stage1_covariate_sensitivity.tsv", sep="\t")
    assert len(cv) == 4 and set(cv["model"]) == {"logNc_only", "logNc+logMass+clade"}
    cm = cv[cv["model"] == "logNc+logMass+clade"]
    assert len(cm) == 2
    assert cm[["high_resid_n_negative", "high_resid_n"]].notna().all().all()
    assert (cm["high_resid_n_negative"] >= 0).all()
    assert (cm["high_resid_n_negative"] <= cm["high_resid_n"]).all()
    assert cm[["high_resid_mean", "high_resid_median", "high_resid_census_r2",
               "high_resid_slope_logNc"]].notna().all().all()
    assert cm["high_resid_census_r2"].between(0, 1).all()
    assert cv["note"].str.contains("systematic extrapolation").all()
    rs = pd.read_csv(OUT / "stage1_rejection_scope.tsv", sep="\t")
    assert len(rs) >= 5 and rs["classification"].notna().all()
    assert not (OUT / "stage1_window_block_sensitivity.tsv").exists()
    # Input staging and dependency instructions: validate required mapped files
    # rather than requiring exact directory totals (the 1,045-file upstream
    # legacy directory must work as a documented override).
    legacy_files = {p.name: p for p in legacy_dir.glob("*.win")}
    current_files = {p.name: p for p in current_dir.glob("*.win")}
    qc = pd.read_csv(ROOT / "results/vgp500/v1/pi_per_pair_qc.tsv", sep="\t")
    def expected_window_names(df):
        sp_set = set(df["species"])
        out = set()
        for row in qc.itertuples(index=False):
            if row.species not in sp_set:
                continue
            parts = str(row.pair_id).split("__")
            keys = ([f"{parts[0]}_vs_{parts[1]}", f"{parts[1]}_vs_{parts[0]}"]
                    if len(parts) == 2 else [str(row.pair_id).replace("__", "_vs_")])
            for k in keys:
                out.add(k + ".win")
        return out
    legacy_required = expected_window_names(frames["legacy_primary"])
    current_required = expected_window_names(frames["current_paf_matched"])
    # One reciprocal Pan paniscus direction is absent from both window archives;
    # the analysis maps the 529 legacy / 527 current direction files that exist
    # and reproduce the primary species estimator.
    legacy_present_required = legacy_required & set(legacy_files)
    current_present_required = current_required & set(current_files)
    assert len(legacy_present_required) == 529, len(legacy_present_required)
    assert len(current_present_required) == 527, len(current_present_required)
    assert all(legacy_files[n].exists() for n in legacy_present_required)
    assert all(current_files[n].exists() for n in current_present_required)
    assert len(override_reads) >= 22
    for mask, read_path, base in override_reads:
        assert Path(read_path).parent.resolve() == Path(base).resolve(), (mask, read_path, base)
    # Required-file manifest drives validation; no directory-total lower bound.
    manifest = pd.read_csv(OUT / "stage1_required_windows.tsv", sep="\t")
    assert len(manifest) == 1056
    man_counts = manifest.groupby("mask")["file_name"].nunique().to_dict()
    assert man_counts.get("legacy_primary") == 529
    assert man_counts.get("current_paf_matched") == 527
    assert set(manifest.loc[manifest["mask"] == "legacy_primary", "file_name"]) == legacy_present_required
    assert set(manifest.loc[manifest["mask"] == "current_paf_matched", "file_name"]) == current_present_required
    assert ses._missing_required_windows(manifest, {"legacy_primary": legacy_dir,
                                                    "current_paf_matched": current_dir}) == {}
    fake_manifest = pd.DataFrame([dict(mask="current_paf_matched", file_name="MISSING_REQUIRED.win")])
    miss = ses._missing_required_windows(fake_manifest, {"legacy_primary": legacy_dir,
                                                         "current_paf_matched": current_dir})
    assert miss == {"current_paf_matched": ["MISSING_REQUIRED.win"]}
    assert ses._manifest_matches(manifest, manifest.copy()) is True
    bad_man = manifest.copy(); bad_man.loc[0, "file_name"] = "DIFFERENT_REQUIRED.win"
    assert ses._manifest_matches(manifest, bad_man) is False
    readme = (OUT / "README.md").read_text()
    for req in ["## Requirements", "## Input staging", "VGP_LEGACY_WINDOWS",
                "VGP_CURRENT_WINDOWS", "numpy", "pandas", "scipy", "Rscript",
                "ape", "nlme", "1,045", "1,053", "1,050", "529", "527",
                "stage1_required_windows.tsv", "required mapped files"]:
        assert req in readme, req

    # Reclassified-mask block jackknife sensitivity.
    mrt = pd.read_csv(OUT / "stage1_mask_reestimation_sensitivity.tsv", sep="\t")
    assert len(mrt) == len(drow)
    sup_mr = mrt[mrt["spatial_status"] == "ok"]
    assert len(sup_mr) == 852
    assert sup_mr["mask_reest_relative_se"].notna().all()
    assert (sup_mr["mask_reest_relative_se"] >= 0).all()
    assert (sup_mr["fixed_block_jackknife_relative_se"] > 0).all()
    unsup_mr = mrt[mrt["spatial_status"] != "ok"]
    assert unsup_mr["mask_reest_relative_se"].isna().all()
    scom_rows = sup_mr[sup_mr["species"].str.startswith("Scomber scombrus")]
    assert len(scom_rows) == 2
    for _, sr in scom_rows.iterrows():
        ind = independent_mask_reest(resolve_window(sr["mask"], sr["window_file"]))
        assert abs(ind["fixed_relative"] - float(sr["fixed_block_jackknife_relative_se"])) <= 1e-10
        assert abs(ind["mask_reest_relative"] - float(sr["mask_reest_relative_se"])) <= 1e-10
        assert abs(ind["mask_reest_factor"] - float(sr["mask_reest_factor"])) <= 1e-8
        assert ind["mask_reest_relative"] > ind["fixed_relative"]
    assert abs(float(scom_rows.loc[scom_rows["mask"] == "legacy_primary", "fixed_block_jackknife_relative_se"].iloc[0]) - 0.0757021193) < 1e-8
    assert abs(float(scom_rows.loc[scom_rows["mask"] == "legacy_primary", "mask_reest_relative_se"].iloc[0]) - 0.2423169968) < 1e-8
    assert abs(float(scom_rows.loc[scom_rows["mask"] == "current_paf_matched", "fixed_block_jackknife_relative_se"].iloc[0]) - 0.0700315293) < 1e-8
    assert abs(float(scom_rows.loc[scom_rows["mask"] == "current_paf_matched", "mask_reest_relative_se"].iloc[0]) - 0.1397632309) < 1e-8

    # Clade-matched lower-census comparator, composition counts and reweighting.
    clm = pd.read_csv(OUT / "stage1_clade_matched_null.tsv", sep="\t")
    assert len(clm) == 4
    clm_u = clm[clm["comparator"] == "clade_matched_Birds_Fish"]
    clm_r = clm[clm["comparator"] == "clade_proportion_reweighted"]
    assert len(clm_u) == 2 and len(clm_r) == 2
    for _, cr in clm_u.iterrows():
        df = frames[cr["mask"]]
        high = df["nc"].to_numpy(float) >= 1e9
        clades = sorted(df.loc[high, "clade"].dropna().unique())
        low = ((df["nc"].to_numpy(float) >= 1e7) & (df["nc"].to_numpy(float) < 1e9) &
               df["clade"].isin(clades).to_numpy())
        st = _cal_stats(df, low, high)
        for col in ["n_low", "n_high", "slope_logNc", "low_resid_sd", "high_resid_sd",
                    "p_le_empirical_trend", "required_sigma_alpha05", "raw_high_sd"]:
            assert abs(float(st[col]) - float(cr[col])) <= 1e-11, (cr["mask"], col)
        lc = json.loads(cr["low_clade_counts"]); hc_counts = json.loads(cr["high_clade_counts"])
        assert lc.get("Birds") == 54 and lc.get("Fish") == 9
        assert hc_counts.get("Birds") == 2 and hc_counts.get("Fish") == 7
    assert clm_u["p_le_empirical_trend"].between(0, 1).all()
    # Independently recompute the clade-proportion-reweighted lower comparator.
    for _, cr in clm_r.iterrows():
        df = frames[cr["mask"]]
        x = np.log10(df["nc"].to_numpy(float)); y = np.log10(df["pi_total"].to_numpy(float))
        high = df["nc"].to_numpy(float) >= 1e9
        clades = sorted(df.loc[high, "clade"].dropna().unique())
        low = ((df["nc"].to_numpy(float) >= 1e7) & (df["nc"].to_numpy(float) < 1e9) &
               df["clade"].isin(clades).to_numpy())
        hp = df.loc[high, "clade"].value_counts(normalize=True)
        lc = df.loc[low, "clade"].value_counts()
        w = np.array([hp.get(cl, 0.0) / lc.get(cl, 1.0) for cl in df.loc[low, "clade"]], float)
        w = w / w.sum()
        X = np.column_stack([np.ones(int(low.sum())), x[low]])
        sw = np.sqrt(w)
        b = np.linalg.lstsq(X * sw[:, None], y[low] * sw, rcond=None)[0]
        lo_res = y[low] - X @ b
        s_lo = float(np.sqrt(np.sum(w * lo_res ** 2) / max(1e-300, 1.0 - np.sum(w ** 2))))
        hi_res = y[high] - (b[0] + b[1] * x[high])
        s_hi = float(np.std(hi_res, ddof=1))
        dfree = int(high.sum()) - 1
        from scipy.stats import chi2
        p = float(chi2.cdf(dfree * s_hi * s_hi / (s_lo * s_lo), dfree))
        assert abs(p - float(cr["p_le_empirical_trend"])) <= 1e-10
        assert abs(b[1] - float(cr["slope_logNc"])) <= 1e-10
        assert abs(s_lo - float(cr["low_resid_sd"])) <= 1e-10
    assert clm_r["p_le_empirical_trend"].between(0, 1).all()

    # Census-source sensitivity.
    src = pd.read_csv(OUT / "stage1_source_sensitivity.tsv", sep="\t")
    assert {"lower_matched_high_source_groups",
            "leave_one_high_source_group_out_lower",
            "leave_one_lower_source_group_out"}.issubset(set(src["analysis"]))
    assert src["p_le_empirical_trend"].dropna().between(0, 1).all()
    src_match = src[src["analysis"] == "lower_matched_high_source_groups"]
    assert len(src_match) == 2
    for _, rr in src_match.iterrows():
        df = frames[rr["mask"]]
        high = df["nc"].to_numpy(float) >= 1e9
        groups = sorted(df.loc[high, "census_source_group"].dropna().unique())
        low = ((df["nc"].to_numpy(float) >= 1e7) & (df["nc"].to_numpy(float) < 1e9) &
               df["census_source_group"].isin(groups).to_numpy())
        st = _cal_stats(df, low, high)
        assert abs(st["p_le_empirical_trend"] - float(rr["p_le_empirical_trend"])) <= 1e-11
        assert abs(st["high_resid_sd"] - float(rr["high_resid_sd"])) <= 1e-12
    assert len(src[src["analysis"] == "leave_one_high_source_group_out_lower"]) >= 6
    assert len(src[src["analysis"] == "leave_one_lower_source_group_out"]) >= 8

    # Archived census-interval endpoint sensitivity.
    ints = pd.read_csv(OUT / "stage1_interval_sensitivity.tsv", sep="\t")
    assert len(ints) == 6
    assert (ints["n_intervals"] == 89).all()
    ci = s1.build_census_intervals(g)
    assert len(ci) == 89
    rec = ci.set_index("species")
    for _, ir in ints.iterrows():
        df = frames[ir["mask"]].copy()
        matched = df["species"].isin(rec.index).to_numpy()
        if ir["endpoint"] != "point":
            df.loc[matched, "nc"] = rec.loc[df.loc[matched, "species"], ir["endpoint"]].to_numpy(float)
        ncv = df["nc"].to_numpy(float)
        high = ncv >= 1e9
        low = (ncv >= 1e7) & (ncv < 1e9)
        clades = sorted(df.loc[high, "clade"].dropna().unique())
        low_cl = low & df["clade"].isin(clades).to_numpy()
        st_all = _cal_stats(df, low, high)
        st_cl = _cal_stats(df, low_cl, high)
        assert int(matched.sum()) == int(ir["n_intervals_matched"])
        assert int(high.sum()) == int(ir["n_high_1e9"])
        assert abs(st_all["p_le_empirical_trend"] - float(ir["all_lower_p_le_empirical_trend"])) <= 1e-11
        assert abs(st_cl["p_le_empirical_trend"] - float(ir["clade_matched_p_le_empirical_trend"])) <= 1e-11
        assert abs(float(np.std(np.log10(df.loc[high, "pi_total"].to_numpy(float)), ddof=1)) -
                   float(ir["high1e9_log10_sd"])) <= 1e-12
        nint = int(ir["n_high_1e9_with_interval"])
        assert 0 <= nint <= int(ir["n_high_1e9"])
        assert abs(float(ir["high_1e9_interval_coverage"]) -
                   nint / max(int(ir["n_high_1e9"]), 1)) <= 1e-12

    # Model-relative required-compensation table.
    rc = pd.read_csv(OUT / "stage1_required_compensation.tsv", sep="\t")
    assert len(rc) >= 6
    for _, rr in rc.iterrows():
        miss = max(0.0, float(rr["lower_resid_sd"]) ** 2 - float(rr["high_resid_sd"]) ** 2)
        extra = float(np.sqrt(miss))
        assert abs(miss - float(rr["missing_log10_variance"])) <= 1e-12
        assert abs(extra - float(rr["required_additional_log10_sd"])) <= 1e-12
        assert abs(10.0 ** extra - float(rr["multiplicative_factor"])) <= 1e-10
    assert set(rc["comparator"]) >= {"all_lower_all_clades", "clade_matched_Birds_Fish",
                                     "clade_proportion_reweighted", "source_matched_high_groups"}
    assert rc["interpretation"].str.contains("not biological calibration").all()

    # Decomposed genomic/technical sensitivity with species-level G averaging.
    gs = pd.read_csv(OUT / "stage1_genealogical_sensitivity.tsv", sep="\t")
    assert {"group_phi_scenario", "group_effective_units_scenario",
            "high_species_phi_scenario", "high_species_effective_units_scenario"}.issubset(set(gs["row_type"]))
    assert "C" not in gs.columns and "n_gene_coalescent" not in gs.columns
    grp = gs[gs["row_type"] == "group_phi_scenario"]
    assert set(grp["phi"].unique()) == {1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0}
    assert len(grp) == 32
    for _, rr in grp.iterrows():
        assert abs(float(rr["technical_proxy_var"]) -
                   (float(rr["total_proxy_measurement_var"]) - float(rr["genomic_proxy_var"]))) <= 1e-12
        assert abs(float(rr["technical_fraction"]) -
                   float(rr["technical_proxy_var"]) / float(rr["total_proxy_measurement_var"])) <= 1e-10
        assert abs(float(rr["inflated_genomic_var"]) -
                   float(rr["phi"]) * float(rr["genomic_proxy_var"])) <= 1e-12
        assert abs(float(rr["inflated_total_var"]) -
                   (float(rr["technical_proxy_var"]) + float(rr["inflated_genomic_var"]))) <= 1e-12
        raw_lat = float(rr["observed_log_var"]) - float(rr["inflated_total_var"])
        feas = bool(raw_lat >= -1e-12)
        assert bool(rr["feasible_scenario"]) == feas
        if feas:
            assert abs(float(rr["latent_var_after_proxy"]) - max(0.0, raw_lat)) <= 1e-12
            assert np.isfinite(float(rr["latent_sd_after_proxy"]))
        else:
            assert pd.isna(rr["latent_var_after_proxy"]) and pd.isna(rr["latent_sd_after_proxy"])
        expected_phi = ((float(rr["observed_log_var"]) - float(rr["technical_proxy_var"])) /
                        float(rr["genomic_proxy_var"]))
        assert abs(float(rr["phi_break_even"]) - expected_phi) <= 1e-8
        assert "not estimated true genealogical replication" in rr["note"]
    leg1 = grp[(grp["mask"] == "legacy_primary") & (grp["threshold"] == 1e9)].iloc[0]
    cur1 = grp[(grp["mask"] == "current_paf_matched") & (grp["threshold"] == 1e9)].iloc[0]
    assert abs(float(leg1["phi_break_even"]) - 56.705479) < 1e-4
    assert abs(float(cur1["phi_break_even"]) - 64.145937) < 1e-4
    assert abs(float(leg1["technical_fraction"]) - 0.892752) < 1e-5
    assert abs(float(cur1["technical_fraction"]) - 0.879802) < 1e-5
    # Species-level effective-units G scenarios: average actual species
    # t_s + (b_s/G)*g_s before solving break-even.
    grp_g = gs[gs["row_type"] == "group_effective_units_scenario"]
    assert set(grp_g["G"].unique()) == {1.0, 2.0, 3.0, 4.0, 5.0, 10.0, 20.0, 50.0, 100.0, 1000.0}
    assert len(grp_g) == 40
    hc_out = pd.read_csv(OUT / "stage1_high_census_taxa.tsv", sep="\t")
    for _, rr in grp_g.iterrows():
        hcm = hc_out[(hc_out["mask"] == rr["mask"]) & (hc_out["nc"] >= float(rr["threshold"]))]
        g_s = hcm["log10_var_within"].clip(lower=0)
        t_s = (hcm["log10_var_total"] - g_s).clip(lower=0)
        pred = t_s + (hcm["b_eff_min"] / float(rr["G"])) * g_s
        assert abs(float(rr["inflated_total_var"]) - float(pred.mean())) <= 1e-10
        raw_lat = float(rr["observed_log_var"]) - float(pred.mean())
        feas = bool(raw_lat >= -1e-12)
        assert bool(rr["feasible_scenario"]) == feas
        if feas:
            assert abs(float(rr["latent_var_after_proxy"]) - max(0.0, raw_lat)) <= 1e-12
            assert np.isfinite(float(rr["latent_sd_after_proxy"]))
        else:
            assert pd.isna(rr["latent_var_after_proxy"]) and pd.isna(rr["latent_sd_after_proxy"])
        denom = float(rr["observed_log_var"]) - float(t_s.mean())
        exp_gbreak = float((hcm["b_eff_min"] * g_s).mean()) / denom
        assert abs(float(rr["g_break_even"]) - exp_gbreak) <= 1e-8
        assert "not estimated true genealogical replication" in rr["note"]
    gl1 = grp_g[(grp_g["mask"] == "legacy_primary") & (grp_g["threshold"] == 1e9)].iloc[0]
    gc1 = grp_g[(grp_g["mask"] == "current_paf_matched") & (grp_g["threshold"] == 1e9)].iloc[0]
    assert abs(float(gl1["g_break_even"]) - 3.456348272) < 1e-6
    assert abs(float(gc1["g_break_even"]) - 3.062160702) < 1e-6
    # Species rows must use species-specific variances, not group averages.
    sp_rows = gs[gs["row_type"] == "high_species_effective_units_scenario"]
    assert len(sp_rows) > 0
    for _, rr in sp_rows.head(20).iterrows():
        hrow = hc_out[(hc_out["mask"] == rr["mask"]) &
                      (hc_out["species"] == rr["species"])].iloc[0]
        assert abs(float(rr["genomic_proxy_var"]) - max(0.0, float(hrow["log10_var_within"]))) <= 1e-10
        expected_t = max(0.0, float(hrow["log10_var_total"]) - max(0.0, float(hrow["log10_var_within"])))
        assert abs(float(rr["technical_proxy_var"]) - expected_t) <= 1e-10
        phi_s = float(hrow["b_eff_min"]) / float(rr["G"])
        assert abs(float(rr["inflated_genomic_var"]) - phi_s * float(rr["genomic_proxy_var"])) <= 1e-10
    assert len(gs[gs["row_type"] == "high_species_phi_scenario"]) > 0
    assert int((~gs["feasible_scenario"]).sum()) == 161
    assert int((~grp_g["feasible_scenario"]).sum() + (~grp["feasible_scenario"]).sum()) == 25    # Species rows must carry species-specific G_break, not copy group value.
    sp_g = gs[gs["row_type"] == "high_species_effective_units_scenario"].drop_duplicates(["mask", "threshold", "species"])
    for _, rr in sp_g.iterrows():
        hrow = hc_out[(hc_out["mask"] == rr["mask"]) & (hc_out["species"] == rr["species"])].iloc[0]
        grp_obs = grp_g[(grp_g["mask"] == rr["mask"]) & (grp_g["threshold"] == rr["threshold"])].iloc[0]["observed_log_var"]
        g_s = max(0.0, float(hrow["log10_var_within"]))
        t_s = max(0.0, float(hrow["log10_var_total"]) - g_s)
        denom = float(grp_obs) - t_s
        if denom > 0:
            exp_g = float(hrow["b_eff_min"]) * g_s / denom
            assert abs(float(rr["g_break_even"]) - exp_g) <= 1e-8
        assert abs(float(rr["group_g_break_even"]) - float(grp_g[(grp_g["mask"] == rr["mask"]) & (grp_g["threshold"] == rr["threshold"])].iloc[0]["g_break_even"])) <= 1e-8
    leg_sp = sp_g[(sp_g["mask"] == "legacy_primary") & (sp_g["threshold"] == 1e9)]["g_break_even"]
    assert leg_sp.min() < 2.0 and leg_sp.max() > 8.0
    # Species rows must also carry species-specific phi_break, distinct from group value.
    sp_phi = gs[gs["row_type"] == "high_species_effective_units_scenario"].drop_duplicates(["mask", "threshold", "species"])
    for _, rr in sp_phi.iterrows():
        hrow = hc_out[(hc_out["mask"] == rr["mask"]) & (hc_out["species"] == rr["species"])].iloc[0]
        grp_obs = grp_g[(grp_g["mask"] == rr["mask"]) & (grp_g["threshold"] == rr["threshold"])].iloc[0]["observed_log_var"]
        g_s = max(0.0, float(hrow["log10_var_within"]))
        t_s = max(0.0, float(hrow["log10_var_total"]) - g_s)
        exp_phi = (float(grp_obs) - t_s) / g_s if g_s > 0 else np.nan
        if np.isfinite(exp_phi):
            assert abs(float(rr["phi_break_even"]) - exp_phi) <= 1e-8
        assert abs(float(rr["group_phi_break_even"]) - float(leg1["phi_break_even"])) <= 1e-8 if rr["mask"] == "legacy_primary" and rr["threshold"] == 1e9 else True
    leg_phi = sp_phi[(sp_phi["mask"] == "legacy_primary") & (sp_phi["threshold"] == 1e9)]["phi_break_even"]
    assert leg_phi.min() < 20.0 and leg_phi.max() > 200.0

    # Mutation-ancestry covariance and genealogical-shortening bounds.
    cb = pd.read_csv(OUT / "stage1_compensation_bounds.tsv", sep="\t")
    assert {"summary", "mutation_ancestry_covariance", "combined"}.issubset(set(cb["scenario_type"]))
    cb_sum = cb[cb["scenario_type"] == "summary"]
    assert len(cb_sum) == 8
    assert {"all_lower_all_clades", "clade_matched_Birds_Fish",
            "clade_proportion_reweighted", "source_matched_high_groups"}.issubset(set(cb["comparator"]))
    for _, rr in cb_sum.iterrows():
        obs_var = float(rr["high_resid_sd"]) ** 2
        low_var = float(rr["lower_resid_sd"]) ** 2
        assert abs(float(rr["variance_ratio_high_low"]) - obs_var / low_var) <= 1e-10
        assert abs(float(rr["pure_genealogy_required_T_sd"]) - float(rr["high_resid_sd"])) <= 1e-12
        assert abs(float(rr["pure_genealogy_T_sd_fraction"]) -
                   float(rr["high_resid_sd"]) / float(rr["lower_resid_sd"])) <= 1e-10
        assert abs(float(rr["mean_multiplicative_shift_vs_lower_trend"]) -
                   10.0 ** float(rr["observed_high_resid_mean"])) <= 1e-10
        assert abs(float(rr["min_mu_sd_perfect_negative_covariance"]) -
                   max(0.0, float(rr["lower_resid_sd"]) - float(rr["high_resid_sd"]))) <= 1e-10
    cb_sc = cb[cb["scenario_type"] != "summary"]
    for _, rr in cb_sc.iterrows():
        st, sm = float(rr["sigma_T"]), float(rr["sigma_mu"])
        obs_var = float(rr["high_resid_sd"]) ** 2
        cov_req = (obs_var - st * st - sm * sm) / 2.0
        rho_req = cov_req / (st * sm)
        assert abs(float(rr["cov_required"]) - cov_req) <= 1e-10
        assert abs(float(rr["rho_required"]) - rho_req) <= 1e-10
        assert bool(rr["feasible"]) == (abs(rho_req) <= 1.0)
        assert "model-relative" in rr["note"]
    assert cb["note"].str.contains("not independent|model-relative").all()
    src_leg = cb_sum[(cb_sum["mask"] == "legacy_primary") &
                     (cb_sum["comparator"] == "source_matched_high_groups")].iloc[0]
    src_cur = cb_sum[(cb_sum["mask"] == "current_paf_matched") &
                     (cb_sum["comparator"] == "source_matched_high_groups")].iloc[0]
    assert abs(float(src_leg["pure_genealogy_T_sd_fraction"]) - 0.619293) < 1e-5
    assert abs(float(src_cur["pure_genealogy_T_sd_fraction"]) - 0.648625) < 1e-5
    assert abs(float(src_leg["pure_genealogy_required_T_sd"]) - 0.167177) < 1e-5
    assert abs(float(src_cur["pure_genealogy_required_T_sd"]) - 0.167863) < 1e-5

    # Data-evaluated mechanism and upper-edge discrimination criteria.
    assert ses._compression_persistence_criterion(
        [0.0001, 0.0001], [0.0001, 0.0001], [0.6, 0.6], [0.0, 0.0]) is True
    assert ses._compression_persistence_criterion(
        [0.9999, 0.0001], [0.0001, 0.0001], [0.6, 0.6], [0.0, 0.0]) is False
    assert ses._individual_replication_criterion({"sp1": {"i1"}}, 2) is False
    assert ses._individual_replication_criterion({"sp1": {"i1", "i2"}}, 2) is True
    assert ses._individual_replication_criterion({"sp1": {"i1", "i2"}, "sp2": {"i1"}}, 2) is False
    assert ses._individual_replication_criterion({"sp1": []}, 2) is False
    # Dummy filenames or unrelated tables must never count as scientific data.
    dummy_df, dummy_src = ses._load_validated_tracked_table(
        {"Scomber_notes.md", "results/vgp500/v1/psmc/failure.txt"},
        ["Scomber_notes.md", "results/vgp500/v1/psmc/failure.txt"], ["species"])
    assert dummy_df is None and dummy_src is None
    # In-memory negative tests for the mechanism evaluators.
    qc_checks = pd.read_csv(ROOT / "results/vgp500/v1/pi_per_pair_qc.tsv", sep="\t")
    high_sp_list = sorted(set(hc["species"]))
    high_set_checks = set(high_sp_list)
    reg_test = pd.DataFrame([
        dict(lineage_id="L1", source_type="published_estimate", source_reference="doi:10.1000/synthetic", inputs_excluded="pi_total,pi_ch,pi_co"),
        dict(lineage_id="L1", source_type="pedigree", source_reference="doi:10.1000/synthetic", inputs_excluded="pi_total,pi_ch,pi_co"),
        dict(lineage_id="L1", source_type="external_demographic_model", source_reference="doi:10.1000/synthetic", inputs_excluded="pi_total,pi_ch,pi_co")])
    # Build synthetic QC inventory with two real-species pairs per high species.
    qc2_rows = list(qc_checks[qc_checks["species"].isin(high_sp_list)].to_dict("records"))
    for sp in high_sp_list:
        for j in (1, 2):
            qc2_rows.append(dict(pair_id=f"SYN_{sp}_{j}", species=sp))
    qc2 = pd.DataFrame(qc2_rows)
    # Rotated species labels must fail even though all pair IDs exist in qc2.
    rot_rows = []
    for i, sp in enumerate(high_sp_list):
        wrong_sp = high_sp_list[(i + 1) % len(high_sp_list)]
        for j in (1, 2):
            rot_rows.append(dict(species=wrong_sp, pair_id=f"SYN_{sp}_{j}", individual_id=f"IND_{sp}_{j}"))
    rot_st, rot_ok = ses._eval_individual_linkage(pd.DataFrame(rot_rows), qc2, high_sp_list, 2)
    assert rot_ok is False and rot_st["n_qc_pairs_validated"] == 0
    assert rot_st["test_status"] == "computed_criterion_not_met"
    proper_rows = []
    for sp in high_sp_list:
        for j in (1, 2):
            proper_rows.append(dict(species=sp, pair_id=f"SYN_{sp}_{j}", individual_id=f"IND_{sp}_{j}"))
    proper_st, proper_ok = ses._eval_individual_linkage(pd.DataFrame(proper_rows), qc2, high_sp_list, 2)
    assert proper_ok is True
    # Two identical mutation measurements per species must give zero between-species SD.
    mu_rows = []
    for sp in high_sp_list:
        mu_rows += [dict(species=sp, mutation_rate=1e-8, independent_source="published_estimate", independent_of_diversity=True,
                         source_type="published_estimate", source_reference="doi:10.1000/synthetic", lineage_id="L1"),
                    dict(species=sp, mutation_rate=1e-8, independent_source="published_estimate", independent_of_diversity=True,
                         source_type="published_estimate", source_reference="doi:10.1000/synthetic", lineage_id="L1")]
    mu_st, mu_ok = ses._eval_mutation_calibration(pd.DataFrame(mu_rows), high_set_checks, cb_sum, hc, reg_test)
    assert mu_ok is False and mu_st["measured_log10_mutation_rate_sd"] == 0.0
    assert mu_st["test_status"] == "computed_criterion_not_met"
    # Duplicating one of two same-species mutation measurements must not change SD.
    base_mu = [dict(species=sp, mutation_rate=1e-8, independent_source="published_estimate",
                    independent_of_diversity=True, source_type="published_estimate",
                    source_reference="doi:10.1000/synthetic", lineage_id="L1") for sp in high_sp_list]
    base_mu[0] = dict(base_mu[0], mutation_rate=2e-8)
    base_mu.append(dict(base_mu[0], mutation_rate=4e-8))
    dbase = pd.DataFrame(base_mu)
    ddup = pd.concat([dbase, pd.DataFrame([dbase.iloc[-1]] * 20)], ignore_index=True)
    mut_base_st, _ = ses._eval_mutation_calibration(dbase, high_set_checks, cb_sum, hc, reg_test)
    mut_dup_st, _ = ses._eval_mutation_calibration(ddup, high_set_checks, cb_sum, hc, reg_test)
    assert abs(mut_base_st["measured_log10_mutation_rate_sd"] - mut_dup_st["measured_log10_mutation_rate_sd"]) < 1e-12
    # Mutation normalization that reduces census slope must fail.
    pi_sp = hc.groupby("species")["pi_total"].median()
    slope_rows = []
    for sp in high_sp_list:
        rate = 1e-8 * float(pi_sp.loc[sp]) / float(pi_sp.min())
        slope_rows.append(dict(species=sp, mutation_rate=rate, independent_source="published_estimate",
                               independent_of_diversity=True, source_type="published_estimate",
                               source_reference="doi:10.1000/synthetic", lineage_id="L1"))
    # Isolate slope safeguard: permissive covariance bounds pass, slope reduction fails.
    cb_test = pd.DataFrame([dict(mask=m, comparator="all_lower_all_clades", lower_resid_sd=0.2,
                                 high_resid_sd=0.18, min_mu_sd_perfect_negative_covariance=0.0)
                            for m in ("legacy_primary", "current_paf_matched")])
    pvec = np.log10(np.array([float(pi_sp.loc[sp]) for sp in high_sp_list]))
    rates = 10.0 ** (-8.0 + 0.5 * (pvec - pvec.mean()))
    slope_rows = [dict(species=sp, mutation_rate=float(rates[i]), independent_source="published_estimate",
                       independent_of_diversity=True, source_type="published_estimate",
                       source_reference="doi:10.1000/synthetic", lineage_id="L1") for i, sp in enumerate(high_sp_list)]
    sl_st, sl_ok = ses._eval_mutation_calibration(pd.DataFrame(slope_rows), high_set_checks, cb_test, hc, reg_test)
    assert all(v["feasible"] and v["meets_min_sd"] for v in sl_st["required_covariance_at_measured_sd"].values())
    assert sl_ok is False
    assert all(0 < sl_st["mutation_normalized_census_slopes"][m] < sl_st["raw_census_slopes"][m] for m in sl_st["raw_census_slopes"])
    assert ses.SLOPE_IMPROVEMENT_MARGIN == 1e-6
    # Identical recombination metrics labelled low/high must fail.
    ident_rows = []
    for sp in high_sp_list:
        ident_rows += [dict(species=sp, recombination_class="low", recombination_metric=1.0, compression_metric=2.0),
                       dict(species=sp, recombination_class="high", recombination_metric=1.0, compression_metric=1.0)]
    id_st, id_ok = ses._eval_linked_selection(pd.DataFrame(ident_rows), high_set_checks)
    assert id_ok is False and id_st["test_status"] == "computed_criterion_not_met"
    # Disjoint low/high species groups must fail.
    link_rows = []
    for i, sp in enumerate(high_sp_list):
        cls = "low" if i < len(high_sp_list) // 2 else "high"
        link_rows.append(dict(species=sp, recombination_class=cls,
                              recombination_metric=1.0 if cls == "low" else 2.0,
                              compression_metric=2.0 if cls == "low" else 1.0))
    link_st, link_ok = ses._eval_linked_selection(pd.DataFrame(link_rows), high_set_checks)
    assert link_ok is False and link_st["n_high_species_with_both_low_high_classes"] == 0
    assert link_st["test_status"] == "computed_criterion_not_met"
    # Eight of nine species opposite must fail; one paired expected passes per frozen threshold.
    opp_rows = []
    for i, sp in enumerate(high_sp_list):
        lo, hi = (2.0, 1.0) if i == 0 else (1.0, 2.0)
        opp_rows += [dict(species=sp, recombination_class="low", recombination_metric=1.0, compression_metric=lo),
                     dict(species=sp, recombination_class="high", recombination_metric=2.0, compression_metric=hi)]
    opp_st, opp_ok = ses._eval_linked_selection(pd.DataFrame(opp_rows), high_set_checks)
    assert opp_ok is False and opp_st["n_high_species_with_both_low_high_classes"] == 9
    paired_rows = [dict(species=high_sp_list[0], recombination_class="low", recombination_metric=1.0, compression_metric=2.0),
                   dict(species=high_sp_list[0], recombination_class="high", recombination_metric=2.0, compression_metric=1.0)]
    paired_st, paired_ok = ses._eval_linked_selection(pd.DataFrame(paired_rows), high_set_checks)
    assert paired_ok is True and paired_st["n_high_species_with_both_low_high_classes"] == 1
    # Duplicating one of heterogeneous observations must not reverse a failed contrast.
    failed = pd.DataFrame([
        dict(species=high_sp_list[0], recombination_class="low", recombination_metric=1.0, compression_metric=1.0),
        dict(species=high_sp_list[0], recombination_class="low", recombination_metric=1.1, compression_metric=1.2),
        dict(species=high_sp_list[0], recombination_class="high", recombination_metric=2.0, compression_metric=1.15)])
    f1, f1_ok = ses._eval_linked_selection(failed, high_set_checks)
    failed_dup = pd.concat([failed, pd.DataFrame([failed.iloc[0]] * 20)], ignore_index=True)
    f2, f2_ok = ses._eval_linked_selection(failed_dup, high_set_checks)
    assert f1_ok is False and f2_ok is False
    assert abs(f1["paired_details"][high_sp_list[0]]["low_minus_high_compression"] -
               f2["paired_details"][high_sp_list[0]]["low_minus_high_compression"]) <= 1e-12
    inf_link = failed.copy(); inf_link.loc[0, "compression_metric"] = np.inf
    _, inf_ok = ses._eval_linked_selection(inf_link, high_set_checks)
    assert inf_ok is False
    # Genealogy calibration: small positive map/Ne fails because predicted variance > observed.
    df_gen_small = pd.DataFrame(dict(species=high_sp_list, genetic_map_length_M=[1e-6] * len(high_sp_list),
                                     Ne=[10.0] * len(high_sp_list),
                                     Ne_source=["pedigree"] * len(high_sp_list),
                                     independent_of_diversity=[True] * len(high_sp_list),
                                     source_type=["pedigree"] * len(high_sp_list),
                                     source_reference=["doi:10.1000/synthetic"] * len(high_sp_list),
                                     lineage_id=["L1"] * len(high_sp_list)))
    gen_st, gen_ok = ses._eval_genealogy_calibration(df_gen_small, high_set_checks, gs, hc, reg_test)
    assert gen_ok is False and gen_st["derived_C_median_4NeM"] > 0
    assert gen_st["test_status"] == "computed_criterion_not_met"
    assert gen_st["group_checks"] and not all(v["passes"] for v in gen_st["group_checks"].values())
    df_circ = df_gen_small.copy(); df_circ["Ne_source"] = "pi_total/(4*mu)"
    df_circ["independent_of_diversity"] = True; df_circ["source_type"] = "published_estimate"
    df_circ["source_reference"] = "pi_total/(4*mu)"
    circ_st, circ_ok = ses._eval_genealogy_calibration(df_circ, high_set_checks, gs, hc, reg_test)
    assert circ_ok is False and circ_st["independence_violations"] == len(high_sp_list)
    assert circ_st["test_status"] == "computed_criterion_not_met"
    for bad_ref, bad_flag, bad_label in [("doi:", True, "pedigree"), ("   ", True, "independent pedigree"),
                                         ("doi:unknown", True, "pedigree"), ("doi:10.1000/x", True, "not independent: inferred from observed pi"), ("doi:10.1000/x", True, "π / (4μ)"), ("doi:10.1000/x", True, "   ")]:
        df_bad = df_gen_small.copy()
        df_bad["source_reference"] = bad_ref; df_bad["independent_of_diversity"] = bad_flag; df_bad["Ne_source"] = bad_label
        bst, bok = ses._eval_genealogy_calibration(df_bad, high_set_checks, gs, hc, reg_test)
        assert bok is False and bst["test_status"] == "computed_criterion_not_met"
    for bad_ref in ["doi:10.1000/Ne=pi/(4u)", "accession:unknown", "PMID:00000"]:
        df_bad = df_gen_small.copy(); df_bad["source_reference"] = bad_ref
        bst, bok = ses._eval_genealogy_calibration(df_bad, high_set_checks, gs, hc, reg_test)
        assert bok is False
    df_inf = df_gen_small.copy(); df_inf.loc[0, "Ne"] = np.inf
    inf_st, inf_ok = ses._eval_genealogy_calibration(df_inf, high_set_checks, gs, hc, reg_test)
    assert inf_ok is False
    # Exactly diversity-proportional Ne must fail numeric circularity check.
    prop_ne = df_gen_small.copy()
    leg_h = hc[hc["mask"] == "legacy_primary"]
    prop_ne["Ne"] = [float(leg_h[leg_h["species"] == sp]["pi_total"].median()) * 1e6 for sp in high_sp_list]
    pne_st, pne_ok = ses._eval_genealogy_calibration(prop_ne, high_set_checks, gs, hc, reg_test)
    assert pne_ok is False and "affine" in pne_st["decision"]
    for mask in ("legacy_primary", "current_paf_matched"):
        for resp in ("pi_total", "pi_co"):
            resp_ne = df_gen_small.copy()
            hsub = hc[hc["mask"] == mask]
            resp_ne["Ne"] = [float(hsub[hsub["species"] == sp][resp].median()) / 4e-8 for sp in high_sp_list]
            rn_st, rn_ok = ses._eval_genealogy_calibration(resp_ne, high_set_checks, gs, hc, reg_test)
            assert rn_ok is False and "affine/rounded" in rn_st["decision"] or "affine" in rn_st["decision"]
    for resp in ("pi_total", "pi_ch", "pi_co"):
        cm = hc.groupby("species")[resp].median()
        for rounded in (False, True):
            cm_ne = df_gen_small.copy()
            vals = [float(cm.loc[sp]) / 4e-8 for sp in high_sp_list]
            if rounded:
                vals = [float(np.round(v)) for v in vals]
            cm_ne["Ne"] = vals
            cst, cok = ses._eval_genealogy_calibration(cm_ne, high_set_checks, gs, hc, reg_test)
            assert cok is False and "affine" in cst["decision"]
    no_lineage = df_gen_small.copy(); no_lineage["lineage_id"] = "UNKNOWN"
    assert ses._lineage_valid(no_lineage, ["Ne", "genetic_map_length_M"], reg_test) is False
    assert ses._lineage_valid(df_gen_small, ["Ne", "genetic_map_length_M"], reg_test) is False
    dup_exact = pd.concat([df_gen_small, df_gen_small.iloc[[0]]], ignore_index=True)
    dex_st, dex_ok = ses._eval_genealogy_calibration(dup_exact, high_set_checks, gs, hc, reg_test)
    assert dex_st["schema_valid"] is True
    dup_conf = pd.concat([df_gen_small, df_gen_small.assign(Ne=df_gen_small["Ne"] + 1.0).iloc[[0]]], ignore_index=True)
    dcf_st, dcf_ok = ses._eval_genealogy_calibration(dup_conf, high_set_checks, gs, hc, reg_test)
    assert dcf_ok is False and "conflicting duplicate" in dcf_st["decision"]
    assert ses._independent_label_valid("pedigree") is True
    assert ses._independent_label_valid("not independent: inferred from observed pi") is False
    # Mutation evaluator must enforce independent_source label too.
    bad_mu = pd.DataFrame([dict(r, independent_source="not independent: inferred from observed pi") for r in mu_rows])
    bm_st, bm_ok = ses._eval_mutation_calibration(bad_mu, high_set_checks, cb_sum, hc, reg_test)
    assert bm_ok is False and bm_st["test_status"] == "computed_criterion_not_met"
    # Individual IDs with trailing spaces / whitespace-only must not create distinct individuals.
    space_rows = [dict(r) for r in proper_rows]
    space_rows[0]["individual_id"] = "IND_" + high_sp_list[0] + "_1   "
    sp_st, sp_ok = ses._eval_individual_linkage(pd.DataFrame(space_rows), qc2, high_sp_list, 2)
    assert sp_ok is True  # trimming keeps two distinct IDs for species 0
    over_rows = [dict(r) for r in proper_rows]
    over_rows[0]["individual_id"] = "IND_" + high_sp_list[0] + "_1"
    over_rows[1]["individual_id"] = "IND_" + high_sp_list[0] + "_1    "
    over_rows[2]["individual_id"] = "   "
    ov_st, ov_ok = ses._eval_individual_linkage(pd.DataFrame(over_rows), qc2, high_sp_list, 2)
    assert ov_ok is False and ov_st["test_status"] == "computed_criterion_not_met"
    # Demography: slope 1.3 and exactly proportional slope 1 both fail (strict margin).
    dem_rows = []
    prop_rows = []
    for sp in high_sp_list:
        dem_rows += [dict(species=sp, census_scale=1.0, ancestry_scale=1.0, source_type="external_demographic_model", source_reference="doi:10.1000/synthetic", independent_of_diversity=True, lineage_id="L1"),
                     dict(species=sp, census_scale=10.0, ancestry_scale=10.0 ** 1.3, source_type="external_demographic_model", source_reference="doi:10.1000/synthetic", independent_of_diversity=True, lineage_id="L1")]
        prop_rows += [dict(species=sp, census_scale=1.0, ancestry_scale=1.0, source_type="external_demographic_model", source_reference="doi:10.1000/synthetic", independent_of_diversity=True, lineage_id="L1"),
                      dict(species=sp, census_scale=10.0, ancestry_scale=10.0, source_type="external_demographic_model", source_reference="doi:10.1000/synthetic", independent_of_diversity=True, lineage_id="L1")]
    dem_st, dem_ok = ses._eval_demography(pd.DataFrame(dem_rows), high_set_checks, reg_test)
    assert dem_ok is False and abs(dem_st["median_log_ancestry_slope"] - 1.3) < 1e-9
    assert dem_st["test_status"] == "computed_criterion_not_met"
    prop_st, prop_ok = ses._eval_demography(pd.DataFrame(prop_rows), high_set_checks, reg_test)
    assert prop_ok is False and prop_st["test_status"] == "computed_criterion_not_met"
    false_rows = [{k: (False if k == "independent_of_diversity" else v) for k, v in dd.items()} for dd in dem_rows]
    false_st, false_ok = ses._eval_demography(pd.DataFrame(false_rows), high_set_checks, reg_test)
    assert false_ok is False and false_st["test_status"] == "computed_criterion_not_met"
    # gBGC: corr +1 fails, and missing GC-conserving passenger metric is schema-invalid.
    gb_rows = []
    for i, sp in enumerate(high_sp_list):
        gb_rows.append(dict(species=sp, conversion_exposure=float(i + 1),
                            gc_changing_share=float(i + 1) * 0.01,
                            gc_conserving_passenger_metric=1.0))
    gb_st, gb_ok = ses._eval_gbgc(pd.DataFrame(gb_rows), high_set_checks)
    assert gb_ok is False and gb_st["exposure_gc_share_correlation"] > 0.99
    assert gb_st["test_status"] == "computed_criterion_not_met"
    # Duplicating one species's row must not change species-level result.
    gb_dup = pd.concat([pd.DataFrame(gb_rows), pd.DataFrame([gb_rows[0]] * 20)], ignore_index=True)
    gb_dup_st, gb_dup_ok = ses._eval_gbgc(gb_dup, high_set_checks)
    assert gb_dup_ok == gb_ok
    assert abs(gb_dup_st["exposure_gc_share_correlation"] - gb_st["exposure_gc_share_correlation"]) < 1e-12
    assert gb_dup_st["median_gc_conserving_passenger_metric"] == gb_st["median_gc_conserving_passenger_metric"]
    # Heterogeneous within-species rows: duplicating only the positive passenger row must not change result.
    het = list(gb_rows)
    het[0] = dict(het[0], conversion_exposure=0.0, gc_changing_share=0.0, gc_conserving_passenger_metric=0.0)
    het = pd.DataFrame(het + [dict(het[0], conversion_exposure=0.5, gc_changing_share=0.005, gc_conserving_passenger_metric=1.0)])
    het_dup = pd.concat([het, pd.DataFrame([het.iloc[-1]] * 20)], ignore_index=True)
    h1, _ = ses._eval_gbgc(het, high_set_checks); h2, _ = ses._eval_gbgc(het_dup, high_set_checks)
    assert abs(h1["exposure_gc_share_correlation"] - h2["exposure_gc_share_correlation"]) < 1e-12
    assert h1["median_gc_conserving_passenger_metric"] == h2["median_gc_conserving_passenger_metric"]
    gb_missing_cols, _ = ses._load_validated_tracked_table(
        {"results/vgp500/v1/direct_conversion_exposure.tsv"},
        ["results/vgp500/v1/direct_conversion_exposure.tsv"],
        ["species", "conversion_exposure", "gc_changing_share", "gc_conserving_passenger_metric"])
    assert gb_missing_cols is None
    # Four infinite passenger metrics cannot count toward nine-species coverage.
    gb_inf = pd.DataFrame(gb_rows)
    for i in range(4):
        gb_inf.loc[i, "gc_conserving_passenger_metric"] = np.inf
    inf_st, inf_ok = ses._eval_gbgc(gb_inf, high_set_checks)
    assert inf_ok is False and inf_st["test_status"] == "computed_required_data_absent"
    assert len(ses._load_independence_registry()) >= 8
    # Actual validator changed-value tests via a temporary registry loader.
    artifact = "analysis/plateau_effective_sampling/stage1_protocol_provenance.json"
    def _make_reg(df, value_cols, include_cols=()):
        canon = ses._canonical_calibration(df, value_cols, include_cols)
        est = ses._lineage_estimate_hash(canon, value_cols, include_cols)
        art_sha = hashlib.sha256((ROOT / artifact).read_bytes()).hexdigest()
        st0 = str(canon.iloc[0].get("source_type", "pedigree"))
        ref0 = str(canon.iloc[0].get("source_reference", "doi:10.1000/synthetic"))
        return pd.DataFrame([dict(lineage_id="L1", source_type=st0,
                                  source_reference=ref0,
                                  inputs_excluded="pi_total,pi_ch,pi_co",
                                  artifact_path=artifact, artifact_sha256=art_sha,
                                  estimate_sha256=est)])
    orig_loader = ses._load_independence_registry
    try:
        # Genealogy: unchanged values pass; changed Ne fails.
        inc_gen = ["independent_of_diversity", "Ne_source"]
        rg = _make_reg(df_gen_small, ["Ne", "genetic_map_length_M"], inc_gen)
        ses._load_independence_registry = lambda: rg
        assert ses._lineage_valid(df_gen_small, ["Ne", "genetic_map_length_M"], None, inc_gen) is True
        changed = df_gen_small.copy(); changed.loc[0, "Ne"] = changed.loc[0, "Ne"] * 2.0
        assert ses._lineage_valid(changed, ["Ne", "genetic_map_length_M"], None, inc_gen) is False
        # Wrong value columns / missing column must fail rather than hash silently.
        assert ses._lineage_valid(df_gen_small, ["mutation_rate"]) is False
        # Demography: changing ancestry slope values must invalidate lineage.
        dem_df = pd.DataFrame(dem_rows)
        inc_dem = ["independent_of_diversity"]
        rd = _make_reg(dem_df, ["census_scale", "ancestry_scale"], inc_dem)
        ses._load_independence_registry = lambda: rd
        assert ses._lineage_valid(dem_df, ["census_scale", "ancestry_scale"], None, inc_dem) is True
        dem_changed = dem_df.copy(); dem_changed.loc[1, "ancestry_scale"] = 10.0 ** 0.5
        assert ses._lineage_valid(dem_changed, ["census_scale", "ancestry_scale"], None, inc_dem) is False
        # Mutation: changing rates invalidates lineage.
        mut_df = pd.DataFrame(mu_rows)
        inc_mut = ["independent_of_diversity", "independent_source"]
        rm = _make_reg(mut_df, ["mutation_rate"], inc_mut)
        ses._load_independence_registry = lambda: rm
        assert ses._lineage_valid(mut_df, ["mutation_rate"], None, inc_mut) is True
        mut_changed = mut_df.copy(); mut_changed.loc[0, "mutation_rate"] *= 2.0
        assert ses._lineage_valid(mut_changed, ["mutation_rate"], None, inc_mut) is False
    finally:
        ses._load_independence_registry = orig_loader
    orig_loader2 = ses._load_independence_registry
    try:
        dem_base = pd.DataFrame(dem_rows)
        rd2 = _make_reg(dem_base, ["census_scale", "ancestry_scale"], ["independent_of_diversity"])
        ses._load_independence_registry = lambda: rd2
        d1, _ = ses._eval_demography(dem_base, high_set_checks)
        dem_note = dem_base.copy()
        dem_note["source_note"] = [np.nan if i % 2 else "ignored" for i in range(len(dem_note))]
        d2, _ = ses._eval_demography(dem_note, high_set_checks)
        assert abs(d1["median_log_ancestry_slope"] - d2["median_log_ancestry_slope"]) <= 1e-12
        mut_base = pd.DataFrame(mu_rows[:18]).copy()
        for i, sp in enumerate(high_sp_list):
            mut_base.loc[2 * i, "mutation_rate"] = 1e-8 * (i + 1)
        mut_base.loc[1, "mutation_rate"] = 2e-8
        rm2 = _make_reg(mut_base, ["mutation_rate"], ["independent_of_diversity", "independent_source"])
        ses._load_independence_registry = lambda: rm2
        m1, _ = ses._eval_mutation_calibration(mut_base, high_set_checks, cb_sum, hc)
        assert m1["lineage_valid"] is True
        mut_case = mut_base.copy(); mut_case.loc[1, "independent_source"] = str(mut_case.loc[1, "independent_source"]).upper()
        m2, _ = ses._eval_mutation_calibration(mut_case, high_set_checks, cb_sum, hc)
        mut_flag = mut_base.copy(); mut_flag.loc[1, "independent_of_diversity"] = "yes"
        m3, _ = ses._eval_mutation_calibration(mut_flag, high_set_checks, cb_sum, hc)
        assert m2["lineage_valid"] and m3["lineage_valid"]
        assert abs(m1["measured_log10_mutation_rate_sd"] - m2["measured_log10_mutation_rate_sd"]) <= 1e-12
        assert abs(m1["measured_log10_mutation_rate_sd"] - m3["measured_log10_mutation_rate_sd"]) <= 1e-12
        assert m1["decision"] == m2["decision"] == m3["decision"]
        # Genealogy flag true->yes invariance with matching lineage.
        df_gen_large = df_gen_small.copy(); df_gen_large["genetic_map_length_M"] = 1e3; df_gen_large["Ne"] = 1e5
        rg2 = _make_reg(df_gen_large, ["genetic_map_length_M", "Ne"], ["independent_of_diversity", "Ne_source"])
        ses._load_independence_registry = lambda: rg2
        g1, _ = ses._eval_genealogy_calibration(df_gen_large, high_set_checks, gs, hc)
        df_gen_flag = df_gen_large.copy(); df_gen_flag.loc[0, "independent_of_diversity"] = "yes"
        g2, _ = ses._eval_genealogy_calibration(df_gen_flag, high_set_checks, gs, hc)
        assert g1["lineage_valid"] and g2["lineage_valid"]
        assert g1["decision"] == g2["decision"]
        # Infinite demographic census must fail safely, not raise LinAlgError.
        dem_inf = dem_base.copy(); dem_inf.loc[0, "census_scale"] = np.inf
        di_st, di_ok = ses._eval_demography(dem_inf, high_set_checks)
        assert di_ok is False and di_st["test_status"] in ("computed_required_data_absent", "computed_criterion_not_met")
    finally:
        ses._load_independence_registry = orig_loader2

    disc = pd.read_csv(OUT / "stage1_discrimination_criteria.tsv", sep="\t")
    expected_h = {"finite_range_compression_vs_extrapolation",
                  "linked_selection_interference",
                  "mutation_rate_life_history_compensation",
                  "reproductive_skew_demography", "repair_linked_gBGC",
                  "individual_representativeness", "genealogical_replication"}
    assert expected_h.issubset(set(disc["hypothesis"]))
    assert {"executable_test", "computed_statistic", "threshold_or_requirement",
            "passes_criterion", "test_status", "decision"}.issubset(set(disc.columns))
    assert disc["computed_statistic"].notna().all() and disc["threshold_or_requirement"].notna().all()
    assert disc["test_status"].notna().all() and disc["decision"].notna().all()
    for _, rr in disc.iterrows():
        passed = bool(rr["passes_criterion"])
        if passed:
            assert rr["test_status"] == "computed_criterion_met"
            assert str(rr["decision"]).startswith("criterion_met")
        else:
            assert rr["test_status"] != "computed_criterion_met"
            assert not str(rr["decision"]).startswith("criterion_met")
    up = disc[disc["hypothesis"] == "finite_range_compression_vs_extrapolation"].iloc[0]
    # Independently reconstruct finite-range decision from source tables.
    src_disc = pd.read_csv(OUT / "stage1_source_sensitivity.tsv", sep="\t")
    src_match_d = src_disc[src_disc["analysis"] == "lower_matched_high_source_groups"].set_index("mask")
    int_d = pd.read_csv(OUT / "stage1_interval_sensitivity.tsv", sep="\t")
    cov_d = pd.read_csv(OUT / "stage1_covariate_sensitivity.tsv", sep="\t")
    cv_m = cov_d[cov_d["model"] == "logNc+logMass+clade"].set_index("mask")
    nf = {m: float(cv_m.loc[m, "high_resid_n_negative"]) / float(cv_m.loc[m, "high_resid_n"])
          for m in ("legacy_primary", "current_paf_matched")}
    ue_disc = pd.read_csv(OUT / "stage1_upper_edge_sensitivity.tsv", sep="\t")
    comp_d = {m: float(clm_r.loc[clm_r["mask"] == m, "p_le_empirical_trend"].iloc[0]) for m in ("legacy_primary", "current_paf_matched")}
    src_d = {m: float(src_match_d.loc[m, "p_le_empirical_trend"]) for m in ("legacy_primary", "current_paf_matched")}
    cov_dct = {m: float(int_d[int_d["mask"] == m]["high_1e9_interval_coverage"].min()) for m in ("legacy_primary", "current_paf_matched")}
    def _indep_crit(pr, ps, cov, nf, alpha=0.05, mincov=0.50):
        return bool(len(pr) and len(ps) and len(cov) and len(nf) and
                    all(np.isfinite(v) and v <= alpha for v in list(pr) + list(ps)) and
                    all(np.isfinite(v) and v >= mincov for v in cov) and
                    all(np.isfinite(v) and v < 1.0 for v in nf))
    missing = [m for m in ("legacy_primary", "current_paf_matched") if m not in comp_d or m not in src_d or m not in cov_dct or m not in nf]
    # Independently recompute empirical upper-edge p-values and check every mask bool.
    for _, ur in ue_disc.iterrows():
        mask = ur["mask"]
        df = frames[mask]
        hp = df[df.nc.to_numpy(float) >= 1e9]["pi_total"].to_numpy(float)
        lp = df[(df.nc.to_numpy(float) >= 1e7) & (df.nc.to_numpy(float) < 1e9)]["pi_total"].to_numpy(float)
        shift = float(hp.mean() - lp.mean()); nmax = float(lp.max() + shift); nmin = float(lp.min() + shift)
        nr = nmax - nmin
        short = 1.0 - float(hp.max()) / nmax; elev = float(hp.min()) / nmin - 1.0
        T_obs = float(min(short, elev))
        rng = np.random.default_rng(42); B = 200000
        samp = lp[rng.integers(0, len(lp), (B, len(hp)))]
        sm = samp.mean(axis=1)
        smax = samp.max(axis=1) + hp.mean() - sm; smin = samp.min(axis=1) + hp.mean() - sm
        T_null = np.minimum(1.0 - smax / nmax, smin / nmin - 1.0)
        q95 = float(np.nanquantile(T_null, 0.95)); pv = float((1.0 + np.sum(T_null >= T_obs)) / (B + 1.0))
        assert abs(T_obs - float(ur["calibrated_statistic_T"])) <= 1e-12
        assert abs(q95 - float(ur["calibrated_null_T_q95"])) <= 1e-12
        assert abs(pv - float(ur["calibrated_p_value"])) <= 1e-12
        expected_sup = bool(pv <= 0.05 and (float(hp.max()) - float(hp.min())) / nr <= 0.95)
        assert isinstance(bool(ur["passes_criterion"]), bool)
        assert bool(ur["passes_criterion"]) == expected_sup
    uvals = list(ue_disc["passes_criterion"])
    bools_ok = bool(len(uvals) == 2 and all(isinstance(v, (bool, np.bool_)) and not pd.isna(v) for v in uvals))
    upper_ok = bool(len(ue_disc) == 2 and set(ue_disc["mask"]) == {"legacy_primary", "current_paf_matched"} and
                    ue_disc["mask"].nunique() == 2 and bools_ok and all(bool(v) for v in uvals))
    persist_base = _indep_crit(list(comp_d.values()), list(src_d.values()), list(cov_dct.values()), list(nf.values()))
    expected_persist = bool(persist_base and upper_ok and len(missing) == 0)
    assert bool(up["passes_criterion"]) == expected_persist
    assert up["test_status"] == ("computed_criterion_met" if expected_persist else "computed_criterion_not_met")
    assert up["decision"] == ("criterion_met" if expected_persist else
                              "not discriminated: composition/source/coverage/extrapolation/upper-edge criterion not met")
    # Positive/negative/duplicate/missing/non-Boolean synthetic cases (independent logic).
    good_comp = {"legacy_primary": 0.01, "current_paf_matched": 0.01}
    good_src = {"legacy_primary": 0.01, "current_paf_matched": 0.01}
    good_cov = {"legacy_primary": 0.6, "current_paf_matched": 0.6}
    good_neg = {"legacy_primary": 0.0, "current_paf_matched": 0.0}
    def _indep_dec(comp, src, cov, neg, ue):
        miss = [m for m in ("legacy_primary", "current_paf_matched") if m not in comp or m not in src or m not in cov or m not in neg]
        uv = list(ue["passes_criterion"]) if len(ue) else []
        b = bool(len(uv) == 2 and all(isinstance(v, (bool, np.bool_)) and not pd.isna(v) for v in uv))
        uo = bool(len(ue) == 2 and set(ue["mask"]) == {"legacy_primary", "current_paf_matched"} and
                  ue["mask"].nunique() == 2 and b and all(bool(v) for v in uv))
        return bool(_indep_crit(list(comp.values()), list(src.values()), list(cov.values()), list(neg.values())) and uo and not miss)
    ue_good = pd.DataFrame([dict(mask="legacy_primary", passes_criterion=True),
                            dict(mask="current_paf_matched", passes_criterion=True)])
    assert _indep_dec(good_comp, good_src, good_cov, good_neg, ue_good) is True
    ue_dup = pd.DataFrame([dict(mask="legacy_primary", passes_criterion=True),
                           dict(mask="legacy_primary", passes_criterion=True)])
    assert _indep_dec(good_comp, good_src, good_cov, good_neg, ue_dup) is False
    ue_nan = pd.DataFrame([dict(mask="legacy_primary", passes_criterion=True),
                           dict(mask="current_paf_matched", passes_criterion=np.nan)])
    assert _indep_dec(good_comp, good_src, good_cov, good_neg, ue_nan) is False
    assert _indep_dec({"legacy_primary": 0.01}, good_src, good_cov, good_neg, ue_good) is False
    assert _indep_dec({"legacy_primary": 0.2, "current_paf_matched": 0.01}, good_src, good_cov, good_neg, ue_good) is False
    # Exercise production decision/validation helpers directly (including NaN/duplicate/int).
    prod_pos = ses._finite_range_decision(good_comp, good_src, good_cov, good_neg, ue_good)
    assert prod_pos["persist_ok"] is True and prod_pos["test_status"] == "computed_criterion_met"
    prod_nan = ses._finite_range_decision(good_comp, good_src, good_cov, good_neg, ue_nan)
    assert prod_nan["persist_ok"] is False
    prod_dup = ses._finite_range_decision(good_comp, good_src, good_cov, good_neg, ue_dup)
    assert prod_dup["persist_ok"] is False
    ue_int = pd.DataFrame([dict(mask="legacy_primary", passes_criterion=1),
                           dict(mask="current_paf_matched", passes_criterion=1)])
    assert ses._upper_edge_mask_support_valid(ue_int) is False
    assert ses._upper_edge_supported(ue_int) is False
    assert ses._upper_edge_mask_support_valid(ue_nan) is False
    assert ses._upper_edge_mask_support_valid(ue_dup) is False
    assert ses._upper_edge_supported(ue_good) is True
    # Every serialized mechanism criterion must match actual tracked source availability.
    tracked = set(subprocess.check_output(["git", "ls-files"], cwd=str(ROOT), text=True).splitlines())
    source_map = {
        "linked_selection_interference": ["results/vgp500/v1/high_census_recombination_contrast.tsv"],
        "mutation_rate_life_history_compensation": ["results/vgp500/v1/independent_mutation_rates.tsv"],
        "reproductive_skew_demography": ["results/vgp500/v1/independent_demographic_trajectories.tsv"],
        "repair_linked_gBGC": ["results/vgp500/v1/direct_conversion_exposure.tsv"],
        "individual_representativeness": ["results/vgp500/v1/individual_pair_map.tsv"],
        "genealogical_replication": ["results/vgp500/v1/independent_map_ne_calibration.tsv"]}
    for hyp, paths in source_map.items():
        rowd = disc[disc["hypothesis"] == hyp].iloc[0]
        st = json.loads(rowd["computed_statistic"])
        expected_src = next((p for p in paths if p in tracked), None)
        assert st.get("data_source") == expected_src
        assert st.get("schema_valid") == (expected_src is not None)
        if expected_src is None:
            assert bool(rowd["passes_criterion"]) is False
            assert rowd["test_status"] == "computed_required_data_absent"
    # Mechanism diagnostics: schema/data absence is recorded, but not required a priori.
    for hyp in ["linked_selection_interference", "mutation_rate_life_history_compensation",
                "reproductive_skew_demography", "repair_linked_gBGC",
                "individual_representativeness", "genealogical_replication"]:
        st = json.loads(disc[disc["hypothesis"] == hyp].iloc[0]["computed_statistic"])
        assert "schema_valid" in st
    gb_stat = json.loads(disc[disc["hypothesis"] == "repair_linked_gBGC"].iloc[0]["computed_statistic"])
    assert gb_stat["prior_model_outcomes_used_as_gate"] is False
    ind_stat = json.loads(disc[disc["hypothesis"] == "individual_representativeness"].iloc[0]["computed_statistic"])
    assert ind_stat["n_unique_high_species"] == 9
    assert ind_stat["n_high_mask_rows"] == 18
    assert 0 <= ind_stat["min_distinct_individuals_per_high_species"] <= 9
    assert ind_stat["assembly_pair_count_is_not_individual_count"] is True
    assert ind_stat["null_or_irrelevant_columns_ignored"] is True
    geneal_disc = disc[disc["hypothesis"] == "genealogical_replication"].iloc[0]
    gd_stat = json.loads(geneal_disc["computed_statistic"])
    assert abs(gd_stat["g_break_even"]["legacy_primary|1e+09"] - 3.456348272) < 1e-6
    assert abs(gd_stat["g_break_even"]["current_paf_matched|1e+09"] - 3.062160702) < 1e-6

    # Individual-level variance sensitivity and upper-edge/lower-tail depletion.
    iv = pd.read_csv(OUT / "stage1_individual_variance_sensitivity.tsv", sep="\t")
    assert len(iv) == 32
    assert iv["max_sigma_individual_allowed"].notna().all()
    assert int((~iv["feasible_scenario"]).sum()) == 22
    for _, rr in iv.iterrows():
        raw_lat = (float(rr["observed_log_var"]) - float(rr["measurement_proxy_var"]) -
                   float(rr["sigma_individual_log10"]) ** 2)
        feas = bool(raw_lat >= -1e-12)
        assert bool(rr["feasible_scenario"]) == feas
        if feas:
            assert abs(float(rr["latent_species_var"]) - max(0.0, raw_lat)) <= 1e-12
            assert np.isfinite(float(rr["latent_species_sd"]))
        else:
            assert pd.isna(rr["latent_species_var"]) and pd.isna(rr["latent_species_sd"])
    ue = pd.read_csv(OUT / "stage1_upper_edge_sensitivity.tsv", sep="\t")
    assert len(ue) == 2
    assert ((ue["passes_criterion"]) ==
            ((ue["calibrated_p_value"] <= 0.05) & (ue["range_ratio"] <= 0.95))).all()
    for _, rr in ue.iterrows():
        assert abs(float(rr["calibrated_statistic_T"]) -
                   min(float(rr["upper_edge_shortfall"]), float(rr["lower_tail_elevation"]))) <= 1e-12
        assert 0 <= float(rr["calibrated_p_value"]) <= 1
        assert 0.049 <= float(rr["validation_false_support_rate"]) <= 0.052
    assert ue["perfect_concentration_supported"].all()
    sim = float(ue["validation_simultaneous_false_support_rate"].iloc[0])
    assert abs(sim - 0.03801) <= 1e-4
    rates_exact = dict(zip(ue["mask"], ue["validation_false_support_rate"]))
    assert abs(rates_exact["legacy_primary"] - 0.050730) <= 1e-5
    assert abs(rates_exact["current_paf_matched"] - 0.049865) <= 1e-5
    assert (ue["validation_power_scale_0_5"] > 0.5).all()
    assert (ue["validation_power_scale_0_25"] > 0.99).all()
    assert (ue["validation_power_scale_0_1"] > 0.999).all()
    pw = pd.read_csv(OUT / "stage1_upper_edge_power.tsv", sep="\t")
    assert len(pw) == 10
    # Detection power: perfectly concentrated high values supported by scalar T test.
    perfect = {}
    for mask, df in frames.items():
        z = df.copy(); hi = z.nc.to_numpy(float) >= 1e9
        z.loc[hi, "pi_total"] = z.loc[hi, "pi_total"].mean()
        perfect[mask] = z
    up_perf, up_perf_power = ses._upper_edge_sensitivity(perfect)
    assert up_perf["passes_criterion"].all()
    assert up_perf["perfect_concentration_supported"].all()

    # Block-deletion maxima are cohort-specific (Nc>=1e9 vs Nc>=1e10).
    bd = pd.read_csv(OUT / "stage1_block_deletion_cohorts.tsv", sep="\t")
    assert len(bd) == 4 and (bd["n_species"] > 0).all()
    for _, rr in bd.iterrows():
        if int(rr["census_threshold"]) == 10_000_000_000:
            assert int(rr["n_species"]) == 5
            exp = 0.010885 if rr["mask"] == "legacy_primary" else 0.009015
            assert abs(float(rr["max_relative_block_deletion"]) - exp) <= 5e-5
        else:
            assert int(rr["n_species"]) == 9
            exp = 0.013962 if rr["mask"] == "legacy_primary" else 0.013437
            assert abs(float(rr["max_relative_block_deletion"]) - exp) <= 5e-5
    assert set(bd[bd["census_threshold"] == 1e9]["max_species"]) == {"Scomber scombrus (Atlantic mackerel)"}

    # Census-proxy neutral null: Ne=Nc, deduplicated published mutation calibration,
    # symmetric four-nucleotide prediction theta/(1+4*theta/3).
    obs = pd.read_csv(OUT / "stage1_census_neutral_null.tsv", sep="\t")
    summ = pd.read_csv(OUT / "stage1_census_neutral_null_summary.tsv", sep="\t")
    cal = pd.read_csv(OUT / "stage1_neutral_calibration.tsv", sep="\t")
    muts = pd.read_csv(OUT / "stage1_neutral_mutation_species.tsv", sep="\t")
    reg = ses._load_independence_registry()
    assert ses._lineage_valid(cal, ["value"], reg,
                              ["parameter", "clade", "species_sd_log10"])
    # Reconstruct mutation calibration from unique species observations.
    assert len(muts) == muts["species"].nunique() == 12
    assert {"Birds", "Fish"}.issubset(set(muts["clade"]))
    mut_cal = cal[cal["parameter"] == "mutation_per_generation"].set_index("clade")
    for cl in ("Birds", "Fish"):
        g = muts[muts["clade"] == cl]["mutation_rate_per_bp_generation"].astype(float).to_numpy()
        assert len(g) > 0
        geo = float(10.0 ** np.mean(np.log10(g)))
        sd = float(np.std(np.log10(g), ddof=1))
        assert abs(geo - float(mut_cal.loc[cl, "value"])) <= max(1e-18, 1e-9 * geo)
        assert abs(sd - float(mut_cal.loc[cl, "species_sd_log10"])) <= 1e-9
    all_g = muts["mutation_rate_per_bp_generation"].astype(float).to_numpy()
    assert abs(float(10.0 ** np.mean(np.log10(all_g))) - float(mut_cal.loc["Birds_and_Fish", "value"])) <= 1e-15
    all_sd = float(np.std(np.log10(all_g), ddof=1))
    assert abs(all_sd - float(mut_cal.loc["Birds_and_Fish", "species_sd_log10"])) <= 1e-9
    mu_by_clade = {str(k): float(v) for k, v in mut_cal["value"].items()}
    inter = pd.read_csv(ROOT / "analysis" / "plateau_target" / "census_intervals.tsv", sep="\t")
    imap = {str(r.species).strip(): (float(r.low), float(r.high)) for _, r in inter.iterrows()}
    assert len(obs) == sum(len(v) for v in frames.values())
    avail = obs[obs["mutation_calibration_available"]]
    assert len(avail) >= 500
    assert avail[["census_nc", "pi_total", "theta_census", "predicted_pi_four_allele",
                  "predicted_pi_infinite_alleles", "required_mu_four_allele",
                  "required_ne_four_allele", "required_ne_over_nc",
                  "implied_nc_overestimate_factor"]].notna().all().all()
    assert (avail["required_mu_four_allele"] > 0).all()
    assert (avail["published_to_required_mu_ratio"] > 0).all()
    assert (avail["predicted_pi_four_allele"].between(0, 0.75)).all()
    assert (avail["predicted_pi_infinite_alleles"].between(0, 1)).all()
    # Independent recomputation of all available rows and all available interval endpoints.
    n_interval_computed = 0
    for _, rr in avail.iterrows():
        dfm = frames[rr["mask"]]
        row = dfm[dfm["species"].astype(str) == str(rr["species"])].iloc[0]
        nc = float(row["nc"]); pi = float(row["pi_total"])
        mu = mu_by_clade[str(row["clade"])]
        theta = 4.0 * nc * mu
        pred4 = theta / (1.0 + (4.0 / 3.0) * theta)
        pred_inf = theta / (1.0 + theta)
        assert abs(theta - float(rr["theta_census"])) <= max(1e-12, 1e-9 * abs(theta))
        assert abs(pred4 - float(rr["predicted_pi_four_allele"])) <= 1e-12
        assert abs(pred_inf - float(rr["predicted_pi_infinite_alleles"])) <= 1e-12
        assert abs(theta - float(rr["predicted_pi_low_diversity"])) <= max(1e-12, 1e-9 * abs(theta))
        assert abs(pi / pred4 - float(rr["observed_over_predicted_four_allele"])) <= 1e-12
        treq = pi / (1.0 - (4.0 / 3.0) * pi)
        mreq = treq / (4.0 * nc)
        nereq = treq / (4.0 * mu)
        assert abs(mreq - float(rr["required_mu_four_allele"])) <= max(1e-30, 1e-9 * abs(mreq))
        assert abs(nereq - float(rr["required_ne_four_allele"])) <= max(1e-9, 1e-9 * abs(nereq))
        assert abs((nereq / nc) - float(rr["required_ne_over_nc"])) <= max(1e-15, 1e-9 * abs(nereq / nc))
        assert abs(mu / mreq - float(rr["published_to_required_mu_ratio"])) <= max(1e-9, 1e-9 * abs(mu / mreq))
        if str(rr["species"]).strip() in imap:
            lo, hi = imap[str(rr["species"]).strip()]
            assert abs(float(rr["census_interval_low"]) - lo) <= 1e-9 * max(1.0, abs(lo))
            assert abs(float(rr["census_interval_high"]) - hi) <= 1e-9 * max(1.0, abs(hi))
            mlo = treq / (4.0 * lo); mhi = treq / (4.0 * hi)
            assert abs(mlo - float(rr["required_mu_at_interval_low_census"])) <= max(1e-30, 1e-9 * abs(mlo))
            assert abs(mhi - float(rr["required_mu_at_interval_high_census"])) <= max(1e-30, 1e-9 * abs(mhi))
            n_interval_computed += 1
    assert n_interval_computed >= 2
    # High-census completeness and independent reconstruction of ALL eight summaries.
    for mask in ("legacy_primary", "current_paf_matched"):
        for th, n_exp in [(1e9, 9), (1e10, 5)]:
            sub = avail[(avail["mask"] == mask) & (avail["census_nc"] >= th)]
            assert len(sub) == n_exp
            assert sub["required_mu_four_allele"].notna().all()
    def _close(a, b, atol=1e-30):
        return abs(float(a) - float(b)) <= max(atol, 1e-9 * abs(float(b)))
    assert _close(1e-15, 1e-15)
    assert not _close(0.0, 1e-15)
    assert not _close(1e-12, 1e-15)
    for mask in ("legacy_primary", "current_paf_matched"):
        for grp, cond in [
            ("all_calibrated", avail["mutation_calibration_available"]),
            ("high_Nc_ge_1e7", avail["high_1e7"]),
            ("high_Nc_ge_1e9", avail["high_1e9"]),
            ("high_Nc_ge_1e10", avail["high_1e10"]),
        ]:
            sub = avail[(avail["mask"] == mask) & cond]
            srow = summ[(summ["mask"] == mask) & (summ["group"] == grp)]
            assert len(srow) == 1
            sr = srow.iloc[0]
            assert int(sr["n"]) == len(sub)
            assert _close(sub["pi_total"].median(), sr["observed_pi_median"])
            if len(sub) >= 2:
                assert _close(np.std(np.log10(sub["pi_total"]), ddof=1), sr["observed_pi_log10_sd"])
                assert _close(np.std(np.log10(sub["predicted_pi_four_allele"]), ddof=1),
                              sr["predicted_pi_four_log10_sd"])
            assert _close(sub["predicted_pi_four_allele"].median(), sr["predicted_pi_four_median"])
            assert _close(sub["predicted_pi_infinite_alleles"].median(), sr["predicted_pi_infinite_median"])
            assert _close(sub["predicted_pi_low_diversity"].median(), sr["predicted_pi_low_median"])
            for col_in, col_out in [
                ("required_mu_four_allele", "required_mu_four_median"),
                ("required_mu_four_allele", "required_mu_four_min"),
                ("required_mu_four_allele", "required_mu_four_max"),
                ("required_ne_over_nc", "required_ne_over_nc_median"),
                ("implied_nc_overestimate_factor", "implied_nc_overestimate_factor_median"),
            ]:
                if col_out.endswith("_min"):
                    val = sub[col_in].min()
                elif col_out.endswith("_max"):
                    val = sub[col_in].max()
                else:
                    val = sub[col_in].median()
                assert _close(val, sr[col_out])
            assert _close(sub["clade_mutation_rate"].median(), sr["published_mu_median"])
            assert _close(sub["published_to_required_mu_ratio"].median(), sr["published_to_required_mu_ratio_median"])
            assert _close(sub["published_to_required_mu_ratio"].min(), sr["published_to_required_mu_ratio_min"])
            assert abs(float((sub["required_mu_four_allele"] < sub["clade_mutation_rate"]).mean()) -
                       float(sr["required_mu_below_published_fraction"])) <= 1e-12
            if len(sub) >= 3:
                sl = float(np.polyfit(sub["log10_census_nc"], sub["required_mu_log10"], 1)[0])
                assert _close(sl, sr["required_mu_log10_slope_vs_log10_nc"])
            rng = sub["required_mu_four_allele"].max() / sub["required_mu_four_allele"].min()
            assert _close(rng, sr["required_mu_decline_factor_max_min"])
            iv = sub[sub["has_census_interval"]]
            assert int(sr["n_with_census_interval"]) == len(iv)
            if len(iv):
                ivf = float((iv["required_mu_at_interval_low_census"] /
                             iv["required_mu_at_interval_high_census"]).median())
                assert _close(ivf, sr["interval_required_mu_factor_median"])
    assert set(summ["mask"]) == {"legacy_primary", "current_paf_matched"}
    assert {"all_calibrated", "high_Nc_ge_1e7", "high_Nc_ge_1e9", "high_Nc_ge_1e10"}.issubset(set(summ["group"]))
    assert len(summ) == 8
    assert (summ["n"] > 0).all()
    assert summ[["required_mu_four_median", "required_mu_log10_slope_vs_log10_nc",
                 "predicted_pi_four_log10_sd", "observed_pi_log10_sd"]].notna().all().all()
    assert int(obs["has_census_interval"].sum()) >= 2
    # Calibration provenance: mammal/reptile clade rates separate from bird/fish.
    clade_counts = avail["clade"].value_counts().to_dict()
    assert clade_counts.get("Mammals", 0) + clade_counts.get("Reptiles", 0) == 215
    assert clade_counts.get("Birds", 0) + clade_counts.get("Fish", 0) == 292
    for mask in ("legacy_primary", "current_paf_matched"):
        hc_cal = avail[(avail["mask"] == mask) & (avail["census_nc"] >= 1e9)]
        assert set(hc_cal["clade"]) == {"Birds", "Fish"}

    # Programmatic Stage4 forecast evidence and holdout qualification.
    fe = pd.read_csv(OUT / "stage1_forecast_evidence.tsv", sep="\t")
    assert len(fe) == 16
    pr4 = pd.read_csv(ROOT / "analysis" / "plateau_stage4" / "stage4_predictions.tsv", sep="\t")
    for _, rr in fe.iterrows():
        df = frames[rr["mask"]]
        sub = df[df["nc"].to_numpy(float) >= float(rr["census_threshold"])]
        p = pr4[(pr4["mask"] == rr["mask"]) & (pr4["split"] == "census_holdout") &
                (pr4["heldout_group"] == rr["holdout_group"]) &
                (pr4["model"] == "continuing_growth") &
                (pr4["component"] == rr["component"]) &
                (pr4["quantile"] == float(rr["quantile"]))][["species", "prediction"]]
        m = sub[["species", rr["component"]]].merge(p, on="species", how="inner")
        assert int(rr["n_high"]) == len(m)
        assert int(rr["n_exceed"]) == int((m[rr["component"]].to_numpy(float) > m["prediction"].to_numpy(float)).sum())
    def _exc(hg, mask, thr, comp, q):
        z = fe[(fe["holdout_group"] == hg) & (fe["mask"] == mask) & (fe["census_threshold"] == thr) &
               (fe["component"] == comp) & (fe["quantile"] == q)]
        return int(z["n_exceed"].iloc[0]), int(z["n_high"].iloc[0])
    assert _exc("nc_ge_1e7", "legacy_primary", 1e9, "pi_total", 0.5) == (9, 9)
    assert _exc("nc_ge_1e7", "current_paf_matched", 1e9, "pi_total", 0.5) == (9, 9)
    assert _exc("nc_ge_1e7", "legacy_primary", 1e10, "pi_co", 0.95) == (5, 5)
    assert _exc("nc_ge_1e7", "current_paf_matched", 1e10, "pi_co", 0.95) == (5, 5)
    assert _exc("nc_ge_1e6", "legacy_primary", 1e9, "pi_total", 0.5) == (8, 9)

    # Protocol provenance and report claim-boundary checks.
    prov = json.loads((OUT / "stage1_protocol_provenance.json").read_text())
    assert ("v6_timeline_from_auditor" in prov and "v7_freeze_time_utc" in prov and
            "v8_freeze_time_utc" in prov and "v9_freeze_time_utc" in prov and
            "v10_freeze_time_utc" in prov and "v11_freeze_time_utc" in prov and
            "v12_freeze_time_utc" in prov and "v13_freeze_time_utc" in prov and
            "v14_freeze_time_utc" in prov)
    assert "post-inspection" in prov["v6_status"].lower()
    assert "prospectively" in prov["v7_status"].lower()
    assert "prospectively" in prov["v8_status"].lower()
    assert "prospectively" in prov["v9_status"].lower()
    assert "not prospectively" in prov["v10_status"].lower()
    assert "prospectively" in prov["v11_status"].lower()
    assert "prospectively" in prov["v12_status"].lower()
    assert "prospectively" in prov["v13_status"].lower()
    assert "prospectively" in prov["v14_status"].lower()
    assert "prospectively" in prov["v15_status"].lower()
    assert "prospectively" in prov["v16_status"].lower()
    assert "prospectively" in prov["v17_status"].lower()
    assert "prospectively" in prov["v18_status"].lower()
    assert "prospectively" in prov["v19_status"].lower()
    assert "not prospectively" in prov["v20_status"].lower()
    assert "prospectively" in prov["v21_status"].lower()
    assert "prospectively" in prov["v22_status"].lower()
    assert "prospectively" in prov["v23_status"].lower()
    assert "prospectively" in prov["v24_status"].lower()
    assert "not prospectively" in prov["v25_status"].lower()
    assert "not prospectively" in prov["v26_status"].lower()
    assert "prospectively" in prov["v27_status"].lower()
    assert "not prospectively" in prov["v28_status"].lower()
    assert "prospectively" in prov["v29_status"].lower()
    assert "prospectively" in prov["v30_status"].lower()
    assert "prospectively" in prov["v31_status"].lower()
    assert "prospectively" in prov["v32_status"].lower()
    assert "prospectively" in prov["v33_status"].lower()
    assert "prospectively" in prov["v34_status"].lower()
    assert "prospectively" in prov["v35_status"].lower()
    assert "prospectively" in prov["v36_status"].lower()
    assert "prospectively" in prov["v37_status"].lower()
    assert "prospectively" in prov["v38_status"].lower()
    assert "not prospectively" in prov["v39_status"].lower()
    assert prov.get("v39_timeline")
    assert "prospectively" in prov["v40_status"].lower()
    assert "prospectively" in prov["v41_status"].lower()
    assert prov.get("v41_freeze_time_utc")
    assert "not prospective" in prov["v42_status"].lower()
    assert prov.get("v42_timeline")
    assert prov.get("v43_freeze_time_utc")
    assert "post-inspection" in prov["v43_status"].lower()
    assert prov.get("v44_freeze_time_utc")
    assert "census-proxy" in prov["v44_status"].lower()
    assert prov.get("v44_timeline")
    assert prov.get("v45_freeze_time_utc")
    assert "prospective" in prov["v45_status"].lower()
    assert "23:10:44" in str(prov["v44_timeline"]) and "23:10:55" in str(prov["v44_timeline"])
    assert prov.get("v46_freeze_time_utc")
    assert "post-audit" in prov["v46_status"].lower()
    assert prov.get("v47_freeze_time_utc")
    assert "documentation" in prov["v47_status"].lower()
    assert prov.get("v10_inspected_corrective_analyses")
    assert prov.get("v20_timeline") and prov.get("v25_timeline") and prov.get("v26_timeline")
    assert prov.get("v28_timeline")
    design = json.loads((OUT / "stage1_design.json").read_text())
    assert design["revision"] == 47
    assert "census_neutral_null" in design
    assert "Ne=Nc" in design["census_neutral_null"]["null"]
    assert "theta/(1+4*theta/3)" in design["census_neutral_null"]["null"]
    assert "mu_required_four" in design["census_neutral_null"]["required_parameters"]
    assert "does not assert" in design["census_neutral_null"]["claims"].lower()
    assert "7 birds, 5 fish" in design["census_neutral_null"]["calibration"]
    assert "215 of 507" in design["census_neutral_null"]["calibration"]
    assert "8 birds" not in design["census_neutral_null"]["calibration"]
    assert "stage1_neutral_growth_sensitivity.tsv" not in design["deliverables"]["outputs"]
    assert "neutral_growth" not in design["numerical_validation"]
    assert "neutral_calibration_limit" not in design["numerical_validation"]
    assert "supersede" not in design["numerical_validation"]["block_deletion_reconciliation"].lower()
    assert "Nc>=1e10" in design["numerical_validation"]["block_deletion_reconciliation"]
    assert "retains rounded 1.09%" in design["numerical_validation"]["block_deletion_reconciliation"]
    assert "census_neutral_null" in design
    assert "prospective" in design["frozen_before"].lower()
    assert "discrimination_decision_thresholds" in design
    assert design["discrimination_decision_thresholds"]["linked_selection_interference"]["min_high_species_with_paired_within_species_low_high_contrast"] == 1
    report_raw = (ROOT / "docs" / "plateau-effective-sampling-stage1.md").read_text()
    report = " ".join(report_raw.split())
    assert "O(1/(2Ne))" not in report
    assert "not an estimated number of independent genealogies" in report
    assert "genetic map length" in report
    assert "independent neutral-growth comparison remains deferred" in report
    assert "trend-refit" in report
    assert "does not show compression removed" in report or "not evidence that compression was removed" in report
    assert "24.23%" in report and "13.98%" in report
    assert "census-source" in report.lower()
    assert "census-interval" in report.lower() or "89 documented" in report
    assert "post-inspection" in report.lower()
    assert "required compensation" in report.lower() or "required-compensation" in report.lower()
    assert "54 birds" in report.lower() and "9 fish" in report.lower()
    assert "2 birds" in report.lower() and "7 fish" in report.lower()
    assert "56.71" in report and "64.15" in report
    assert "89.3%" in report or "0.893" in report
    assert "0.619" in report and "0.649" in report
    assert "3.46" in report or "3.456" in report
    assert "3.06" in report or "3.062" in report
    assert "not estimated true genealogical replication" in report.lower() or "not an estimate of true genealogical replication" in report.lower()
    assert "mutation-ancestry covariance" in report.lower()
    assert "discrimination criteria" in report.lower()
    assert "computed_statistic" in report or "computed" in report.lower()
    assert "tracked" in report.lower()
    assert "1+C" not in report
    assert "1,045" in report or "1,045" in readme
    assert "9 unique" in report.lower() or "nine unique" in report.lower()
    assert "pair_id" in report or "pair-to-individual" in report.lower()
    assert "prior" in report.lower() and "not a gate" in report.lower() or "context only" in report.lower()
    assert "parsed" in report.lower()
    assert "override" in report.lower()
    assert "criterion_not_met" in report or "criterion not met" in report.lower()
    assert "qc" in report.lower()
    assert "within-species" in report.lower()
    assert "4Ne" in report or "4*Ne" in report
    assert "species,pair" in report.lower() or "species–pair" in report.lower() or "species-pair" in report.lower()
    assert "passenger" in report.lower()
    assert "1e-6" in report or "margin" in report.lower()
    assert "circular" in report.lower()
    assert "species-level" in report.lower()
    assert "normalized" in report.lower()
    assert "source_reference" in report.lower() or "source_type" in report.lower()
    assert "deduplic" in report.lower()
    assert "revision 17" in report.lower()
    assert "strictly greater than raw" in report.lower() or "exceeds raw" in report.lower() or "slope>raw" in report.lower()
    assert "allowlist" in report.lower()
    assert "revision 47" in report.lower() and "revision 46" in report.lower() and "revision 45" in report.lower() and "revision 44" in report.lower() and "revision 43" in report.lower() and "revision 42" in report.lower() and "revision 41" in report.lower() and "revision 40" in report.lower()
    assert "census-proxy" in report.lower() and "null" in report.lower()
    assert "symmetric four-nucleotide" in report.lower()
    assert "theta/(1+4*theta/3)" in report.lower()
    assert "required mutation" in report.lower()
    assert "level" in report.lower() and "concentration" in report.lower()
    assert "deduplicated" in report.lower()
    assert "mammals and reptiles" in report.lower()
    assert "215" in report and "use only bird/fish" in report.lower()
    assert "no independent empirical" in report.lower()
    assert "unavailable" in report.lower() and "finite" in report.lower()
    assert "raw" in report.lower() and "manifest" in report.lower()
    assert "1.0885" in report and "0.9015" in report
    assert "1.3962" in report and "1.3437" in report
    assert "Nc>=1e10" in report and "Nc>=1e9" in report
    assert "log/CV compression survives" not in report
    assert "log-variance" in report.lower() and "adjusted-cv" in report.lower() or "adjusted CV" in report
    assert "individual" in report.lower() and "upper-edge" in report.lower()
    assert "additive" in report.lower() and "lower-tail" in report.lower()
    assert "infeasible" in report.lower()
    assert "sample-size" in report.lower()
    assert "perfect" in report.lower()
    assert "5.073" in report or "0.05073" in report
    assert "4.9865" in report or "0.049865" in report
    assert "3.801" in report or "0.03801" in report
    assert "outcome-agnostic" in report.lower() or "outcome agnostic" in report.lower()
    assert "contrast" in report.lower() and "nonmissing" in report.lower()
    assert "3.808" in report and "3.801" in report
    assert "species-specific" in report.lower() or "species-level" in report.lower()
    assert "29/30" in report
    assert "9/9" in report and "5/5" in report and "8/9" in report
    assert "nc_ge_1e7" in report and "nc_ge_1e6" in report
    assert "19:55:42" in report or "post-inspection" in report.lower()
    assert "lineage" in report.lower() and "artifact" in report.lower()
    active_readme = (OUT / "README.md").read_text()
    assert "revision-47 protocol" in active_readme and "revision-40 protocol" not in active_readme
    assert "revision 47" in Path(__file__).parent.joinpath("plateau_effective_sampling.py").read_text().splitlines()[1].lower()
    assert "215 of 507" in active_readme and "mammals and reptiles" in active_readme.lower()
    assert "current revision 46" not in active_readme.lower()
    # The dialectic discovery note is outside Git; validate only when present
    # so the reproducible scientific checks pass on a fresh checkout.
    disc_path = Path(ROOT / ".pi" / "dialectic" / "runs" / "d-20261226T173537-aa575a53" / "discoveries" / "stage-1.md")
    if disc_path.exists():
        disc = disc_path.read_text()
        assert "revision 47" in disc.lower() and "215" in disc
        assert "not a claim of biological impossibility" in disc.lower()
        assert "preferential loss of divergent sequence" in disc.lower()
        assert "revision 46 is on" not in disc.lower()
    print("stage1 v47 effective-sampling checks PASS")
    print("high-census ok/partial:", int((hc.precision_status == "ok").sum()),
          int((hc.precision_status == "partial_spatial_support").sum()))
    print("recomputed high supported directions:", rechecked,
          "max PSD min eigenvalue:", float(psd.psd_min_eigen.min()))
    print("Scomber mask-reest relative jackknife:",
          scom_rows[["mask", "fixed_block_jackknife_relative_se", "mask_reest_relative_se"]].to_dict("records"))
    print("clade-matched p:", clm["p_le_empirical_trend"].tolist())


if __name__ == "__main__":
    main()
