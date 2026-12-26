#!/usr/bin/env python3
"""Independent checks for Stage 1 effective-sampling outputs."""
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
import plateau_effective_sampling as es

OUT = ROOT / "analysis" / "plateau_effective_sampling"
COLS = es.COLS
MISMATCH = es.MISMATCH_COLS


def recompute_block_stats(path, block_mb=10):
    d = pd.read_csv(path, sep="\t", header=None, names=COLS)
    if len(d) and str(d.iloc[0, 0]) == "seq":
        d = d.iloc[1:].copy()
    for c in ["aligned", "start"] + MISMATCH:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[(d.aligned > 0) & d.start.notna() & d.seq.notna()].copy()
    d["mm"] = d[MISMATCH].fillna(0).sum(axis=1)
    d["block"] = d.start.astype(np.int64) // (int(block_mb) * 1_000_000)
    a = d.groupby(["seq", "block"], as_index=False)[["aligned", "mm"]].sum()
    a = a[a.aligned >= es.MIN_BLOCK_ALIGNED].copy()
    assert len(a) >= es.MIN_BLOCKS and a.aligned.sum() >= es.MIN_TOTAL_ALIGNED
    B = len(a); al = a.aligned.to_numpy(float); mm = a.mm.to_numpy(float)
    tot = al.sum(); pooled = mm.sum() / tot
    p = mm / al; w = al / tot
    pm = (mm.sum() - mm) / (tot - al)
    vj = (B - 1) / B * np.sum((pm - pm.mean()) ** 2)
    se = np.sqrt(vj)
    den = 1 - np.sum(w * w)
    s2b = np.sum(w * (p - pooled) ** 2) / den
    vi = s2b * np.sum(w * w)
    deff = vj / vi if vi > 0 else np.nan
    beff = min(B, (1 / np.sum(w * w)) / max(deff, 1.0)) if np.isfinite(deff) else np.nan
    return dict(B=B, total_aligned=float(tot), pooled_pi=float(pooled),
                se_jackknife=float(se), deff=float(deff), b_eff=float(beff),
                rel_se=float(se / pooled))


def main():
    val = json.loads((OUT / "stage1_validation.json").read_text())
    assert all(val["passes"].values()), val["passes"]
    g = s1.load_primary(); gc = s2.current_paf_primary(g)
    conc = pd.read_csv(OUT / "stage1_concentration_summary.tsv", sep="\t")
    frames = {"legacy_primary": g, "current_paf_matched": gc}
    for _, r in conc.iterrows():
        df = frames[r["mask"]]
        lo = float(r["low"]); hi = r["high"]
        sel = df.nc.to_numpy(float) >= lo
        if r["group_type"] == "bin" and np.isfinite(hi):
            sel &= df.nc.to_numpy(float) < float(hi)
        sub = df.loc[sel]
        assert len(sub) == int(r["n"])
        s = np.std(np.log10(sub.pi_total.to_numpy(float)), ddof=1)
        assert (np.isnan(s) and np.isnan(r["log10_sd"])) or abs(s - float(r["log10_sd"])) < 1e-12
        assert abs(float(np.min(sub.pi_total)) - float(r["pi_min"])) < 1e-15
    # Recompute window block precision for several species across both masks.
    prec = pd.read_csv(OUT / "stage1_window_precision.tsv", sep="\t")
    assert len(prec) == len(g) + len(gc)
    assert np.all(prec["status"] == "ok")
    assert np.all(prec["b_eff"] > 0) and np.all(prec["b_eff"] <= prec["n_blocks"] + 1e-12)
    assert np.all(prec["se_jackknife"] > 0) and np.all(prec["relative_se"] > 0)
    checks = []
    for mask in ("legacy_primary", "current_paf_matched"):
        d = prec[prec["mask"] == mask].sort_values("relative_se")
        chosen = [d.iloc[-1], d.iloc[len(d) // 2]]
        for _, row in pd.DataFrame(chosen).iterrows():
            rr = recompute_block_stats(row["chosen_file"], block_mb=10)
            for col, val0 in (("n_blocks", rr["B"]), ("total_aligned", rr["total_aligned"]),
                              ("pooled_pi", rr["pooled_pi"]), ("se_jackknife", rr["se_jackknife"]),
                              ("deff", rr["deff"]), ("b_eff", rr["b_eff"])):
                assert abs(float(row[col]) - float(val0)) <= 1e-10 * max(1.0, abs(float(val0))), (mask, row["species"], col, row[col], val0)
            checks.append(dict(mask=mask, species=row["species"], rel_se=row["relative_se"],
                               b_eff=row["b_eff"], n_blocks=int(row["n_blocks"])))
    # High-census count/table checks.
    hc = pd.read_csv(OUT / "stage1_high_census_taxa.tsv", sep="\t")
    for mask, df in frames.items():
        assert len(df[df.nc >= 1e9]) == len(hc[hc["mask"] == mask])
        assert int((hc[(hc["mask"] == mask) & (hc["window_status"] == "ok")]).shape[0]) == len(df[df.nc >= 1e9])
    # Measurement-variance consistency.
    mv = pd.read_csv(OUT / "stage1_measurement_variance.tsv", sep="\t")
    assert np.all(mv.loc[mv["window_coverage"] >= 0.7, "latent_between_species_sd"] >= 0)
    # Null concentration checks.
    nl = pd.read_csv(OUT / "stage1_null_concentration.tsv", sep="\t")
    assert nl["p_le_observed"].between(0, 1).all()
    assert nl["required_sigma_alpha05"].dropna().gt(0).all()
    assert nl["var_ratio"].dropna().gt(0).all()
    assert (nl["var_ratio_ci_low"].dropna() <= nl["var_ratio"].dropna()).all()
    assert (nl["var_ratio_ci_high"].dropna() >= nl["var_ratio"].dropna()).all()
    rs = pd.read_csv(OUT / "stage1_rejection_scope.tsv", sep="\t")
    assert len(rs) >= 5 and rs["classification"].isna().sum() == 0
    print("stage1 effective-sampling checks PASS")
    print(pd.DataFrame(checks).to_string(index=False))


if __name__ == "__main__":
    main()
