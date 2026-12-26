#!/usr/bin/env python3
"""Independent checks for Stage 1 v4 effective-sampling outputs."""
from __future__ import annotations
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_target as s1
import plateau_joint as s2

OUT = ROOT / "analysis" / "plateau_effective_sampling"
COLS = ["seq", "start", "end", "aligned", "AT", "CG", "AG", "CT", "AC", "GT",
        "cpg", "cpgAT", "cpgCG"]
MIS = ["AT", "CG", "AG", "CT", "AC", "GT"]
LAGS = list(range(1, 11))


def independent_direction_stats(path):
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
    tot = float(core["aligned"].sum())
    p = float(core["mm"].sum() / tot)
    h = core["mm"].to_numpy(float) / core["aligned"].to_numpy(float)
    w = core["aligned"].to_numpy(float) / tot
    var_w = float(np.sum(w * (h - p) ** 2))
    df = pd.DataFrame({"seq": core["seq"].astype(str).to_numpy(),
                       "bin": np.floor(core["start"].to_numpy(float) / 1e6).astype(np.int64),
                       "h": h, "w": w})
    df["hm"] = df["h"] * df["w"]
    g = df.groupby(["seq", "bin"], as_index=False)[["hm", "w"]].sum()
    g["h"] = g["hm"] / np.maximum(g["w"], 1e-300)
    df = g[["seq", "bin", "h", "w"]]
    pcs, covs, wps = {}, {}, {}
    for l in LAGS:
        right = df[["seq", "bin", "h", "w"]].copy(); right["bin"] -= l
        m = df.merge(right, on=["seq", "bin"], suffixes=("_i", "_j"))
        pcs[l] = len(m)
        covs[l] = float(np.mean((m["h_i"] - p) * (m["h_j"] - p))) if len(m) else np.nan
        wps[l] = float(np.sum(m["w_i"] * m["w_j"])) if len(m) else 0.0
    sup = [l for l in LAGS if pcs[l] >= 20]
    ok = (len(sup) >= 5 and pcs[1] / len(core) >= 0.20)
    if ok:
        rho = {l: (float(np.clip(covs[l] / var_w, -0.99, 0.99)) if l in sup else 0.0) for l in LAGS}
        sw2 = float(np.sum(w * w))
        wrw = sw2 + 2 * sum(rho[l] * wps[l] for l in LAGS)
        deff = wrw / sw2
        beff = min(len(core), 1.0 / wrw)
    else:
        deff = beff = np.nan
    return dict(pi_core=p, n_core=len(core), var_w=var_w, n_supported=len(sup),
                support_ok=ok, deff=deff, b_eff=beff)


def main():
    val = json.loads((OUT / "stage1_validation.json").read_text())
    assert all(val["passes"].values()), val["passes"]
    g = s1.load_primary(); gc = s2.current_paf_primary(g)
    frames = {"legacy_primary": g, "current_paf_matched": gc}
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
    # Direction/core/primary reconstruction and effective-count bounds.
    prec = pd.read_csv(OUT / "stage1_window_precision.tsv", sep="\t")
    drow = pd.read_csv(OUT / "stage1_window_direction_precision.tsv", sep="\t")
    assert len(prec) == len(g) + len(gc)
    assert prec["reconstructed_abs_error"].max() <= 1e-10
    assert prec["precision_status"].isin(["ok", "partial_spatial_support"]).all()
    assert int((drow["spatial_status"] == "no_core_windows").sum()) == 10
    finite = drow.loc[drow["b_eff"].notna()]
    assert np.all(finite["spatial_status"] == "ok")
    assert np.all(finite["b_eff"] <= finite["n_core_windows_used"] + 1e-12)
    assert np.all(finite["b_eff"] > 0) and np.all(finite["deff"] > 0)
    # High-census counts/status; partial rows are explicitly not full verification.
    hc = pd.read_csv(OUT / "stage1_high_census_taxa.tsv", sep="\t")
    assert len(hc) == 18
    assert hc["precision_status"].isin(["ok", "partial_spatial_support"]).all()
    assert int((hc["precision_status"] == "ok").sum()) == 4
    assert int((hc["precision_status"] == "partial_spatial_support").sum()) == 14
    assert hc["deff_min"].min() > 1.0
    assert hc["b_eff_min"].min() > 0
    assert np.all(hc["n_directions_spatial_ok"] >= 1)
    # Independent recomputation of one fully supported high-census direction.
    pick = hc[(hc["mask"] == "legacy_primary") & (hc["precision_status"] == "ok")].iloc[0]
    dd = drow[(drow["mask"] == "legacy_primary") &
              (drow["species"] == pick["species"]) &
              (drow["spatial_status"] == "ok")].iloc[0]
    st = independent_direction_stats(dd["window_file"])
    assert abs(st["pi_core"] - float(dd["pi_core_dir"])) <= 1e-15
    assert st["n_core"] == int(dd["n_core_windows_used"])
    assert abs(st["var_w"] - float(dd["var_w"])) <= 1e-15
    assert st["n_supported"] == int(dd["n_supported_lags"])
    assert abs(st["deff"] - float(dd["deff"])) <= 1e-10
    assert abs(st["b_eff"] - float(dd["b_eff"])) <= 1e-8
    # Measurement table complete including open-ended bins, and partial sensitivity
    # is not mislabeled as full-support precision.
    mv = pd.read_csv(OUT / "stage1_measurement_variance.tsv", sep="\t")
    assert len(mv) == len(conc)
    assert mv["label"].str.contains("inf").any()
    assert (mv["latent_between_species_sd_full"].dropna() >= 0).all()
    assert (mv["latent_between_species_sd_partial"].dropna() >= 0).all()
    hc_group = mv[(mv["group_type"] == "cumulative") &
                  (mv["label"].isin(["Nc>=1e+09", "Nc>=1e+10"]))]
    assert (hc_group["full_precision_coverage"] < 0.70).all()
    assert hc_group["latent_between_species_sd_full"].isna().all()
    assert (hc_group["any_precision_coverage"] == 1.0).all()
    # Empirical trend null, Gaussian sensitivity, bootstrap intervals.
    nl = pd.read_csv(OUT / "stage1_null_concentration.tsv", sep="\t")
    assert len(nl) == 4
    assert nl["p_le_empirical_trend"].between(0, 1).all()
    assert nl[[c for c in nl.columns if c.startswith("p_gaussian_sigma_")]].apply(
        lambda s: s.between(0, 1).all()).all()
    assert nl["var_ratio_raw"].gt(0).all() and nl["var_ratio_residual"].gt(0).all()
    assert (nl["var_ratio_raw_ci_low"] <= nl["var_ratio_raw"]).all()
    assert (nl["var_ratio_raw_ci_high"] >= nl["var_ratio_raw"]).all()
    assert (nl["var_ratio_residual_ci_low"] <= nl["var_ratio_residual"]).all()
    assert (nl["var_ratio_residual_ci_high"] >= nl["var_ratio_residual"]).all()
    # Clade, covariate and precision-scaling diagnostics.
    cl = pd.read_csv(OUT / "stage1_clade_sensitivity.tsv", sep="\t")
    assert len(cl) >= 8 and cl["log10_sd"].notna().sum() >= 6
    cv = pd.read_csv(OUT / "stage1_covariate_sensitivity.tsv", sep="\t")
    assert len(cv) == 4 and set(cv["model"]) == {"logNc_only", "logNc+logMass+clade"}
    ps = pd.read_csv(OUT / "stage1_precision_scaling.tsv", sep="\t")
    assert len(ps) == 12
    rs = pd.read_csv(OUT / "stage1_rejection_scope.tsv", sep="\t")
    assert len(rs) >= 5 and rs["classification"].notna().all()
    assert not (OUT / "stage1_window_block_sensitivity.tsv").exists()
    print("stage1 v4 effective-sampling checks PASS")
    print("high-census ok/partial:", int((hc.precision_status == "ok").sum()),
          int((hc.precision_status == "partial_spatial_support").sum()))
    print("recomputed:", pick["species"], "DEFF", st["deff"], "B_eff", st["b_eff"])


if __name__ == "__main__":
    main()
