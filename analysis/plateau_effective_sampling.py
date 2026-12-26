#!/usr/bin/env python3
"""Stage 1 revision 47 of the effective-sampling dialectic.

Corrected core-masked, direction-averaged genomic precision with a positive-
semidefinite weighted Newey-West/Bartlett spatial covariance estimator and
lag-range sensitivity, assembly-pair/reciprocal-direction measurement
components, current-mask core-summary covariates, phylogenetic sensitivity,
clade/covariate and empirical-trend diagnostics, and an explicit separation of
the empirical phenomenon from prior model/correction rejections.  Protocol:
stage1_design.json (revision 47; v1-v46 retained as superseded provenance).
"""
from __future__ import annotations
import hashlib
import json
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2, ncx2

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_target as s1
import plateau_joint as s2

OUT = ROOT / "analysis" / "plateau_effective_sampling"
OUT.mkdir(parents=True, exist_ok=True)
LEGACY_WINDOW_DIR = Path(os.environ.get(
    "VGP_LEGACY_WINDOWS", str(ROOT / "results" / "vgp500" / "v1" / "windowed_1mb")))
CURRENT_WINDOW_DIR = Path(os.environ.get(
    "VGP_CURRENT_WINDOWS", str(ROOT / "results" / "vgp500" / "v1" / "tract_work" / "windows")))
COLS = ["seq", "start", "end", "aligned", "AT", "CG", "AG", "CT", "AC", "GT",
        "cpg", "cpgAT", "cpgCG"]
MISMATCH_COLS = ["AT", "CG", "AG", "CT", "AC", "GT"]
SPATIAL_LAGS = list(range(1, 21))
PRIMARY_LAG_MAX = 10
LAG_RANGES = (5, 10, 20)
MIN_SPATIAL_PAIRS = 20
NULL_SIGMAS = (0.15, 0.25, 0.40)
BOOT_B = 2000
BOOT_SEED = 20261233
N_WORKERS = min(16, os.cpu_count() or 1)
SLOPE_IMPROVEMENT_MARGIN = 1e-6


def _read_win(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t", header=None, names=COLS)
    if len(d) and str(d.iloc[0, 0]) == "seq":
        d = d.iloc[1:].copy()
    for c in ["start", "aligned"] + MISMATCH_COLS:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["seq"] = d["seq"].astype(str)
    d["mm"] = d[MISMATCH_COLS].fillna(0).sum(axis=1)
    return d


def _classify_core(d: pd.DataFrame) -> pd.DataFrame:
    d = d.copy()
    d["dens"] = d["mm"] / np.maximum(1.0, d["aligned"])
    good = d["aligned"] > 10000
    if not good.any():
        return d.iloc[0:0].copy()
    d0 = float(np.median(d.loc[good, "dens"]))
    if not np.isfinite(d0) or d0 <= 0:
        return d.iloc[0:0].copy()
    return d.loc[d["dens"] <= 2.0 * d0].copy()


def _spatial_stats(core: pd.DataFrame) -> dict:
    """Weighted Newey-West/Bartlett HAC precision for one alignment direction.

    For weights w_i proportional to aligned bases and residuals x_i=h_i-p_dir,
    Var_dir(L) = sum_i w_i^2 x_i^2
                 + 2 sum_{l=1..L} (1-l/(L+1)) sum_{pairs at bin lag l} w_i w_j x_i x_j.
    The quadratic form is x^T K x with K the Schur product of the PSD Fejer
    (Bartlett) kernel and the rank-one weight matrix w w^T, hence PSD for every
    sequence arrangement and every L.  Primary L=10 Mb; L=5/10/20 sensitivity.
    """
    d = core[core["aligned"] > 0].copy()
    out = {f"pair_count_lag{l}": 0 for l in SPATIAL_LAGS}
    out.update(dict(
        core_estimable=bool(len(core) > 0),
        spatial_status="no_core_windows" if len(core) == 0 else "insufficient_spatial_support",
        n_core_windows_total=int(len(core)),
        n_core_windows_raw=int(len(d)),
        n_core_windows_used=int(len(d)),
        n_core_bins_used=0,
        core_aligned_total=float(core["aligned"].sum()),
        pi_core_dir=(float(core["mm"].sum() / core["aligned"].sum())
                     if len(core) > 0 and core["aligned"].sum() > 0 else np.nan),
        core_sum_consistency_error=np.nan, var_w=np.nan, ind_var=np.nan,
        wRw=np.nan, deff=np.nan, b_eff=np.nan, se_dir=np.nan,
        relative_se_dir=np.nan, log10_var_dir=np.nan,
        min_pair_count=0, n_supported_lags=0, lag1_pair_fraction=np.nan))
    for L in LAG_RANGES:
        out.update({f"wRw_L{L}": np.nan, f"deff_L{L}": np.nan,
                    f"b_eff_L{L}": np.nan, f"se_dir_L{L}": np.nan,
                    f"relative_se_dir_L{L}": np.nan,
                    f"log10_var_dir_L{L}": np.nan,
                    f"var_hac_L{L}": np.nan})
    if len(d) < 2:
        return out
    total = float(d["aligned"].sum())
    total_mm = float(d["mm"].sum())
    p = total_mm / total
    h = d["mm"].to_numpy(float) / d["aligned"].to_numpy(float)
    w = d["aligned"].to_numpy(float) / total
    var_w = float(np.sum(w * (h - p) ** 2))
    weighted_mean = float(np.sum(w * h))
    out["core_sum_consistency_error"] = abs(weighted_mean - p)
    out["var_w"] = var_w
    if var_w <= 0:
        return out
    dfw = pd.DataFrame({
        "seq": d["seq"].astype(str).to_numpy(),
        "bin": np.floor(d["start"].to_numpy(float) / 1_000_000.0).astype(np.int64),
        "h": h, "w": w})
    dfw["hm"] = dfw["h"] * dfw["w"]
    gg = dfw.groupby(["seq", "bin"], as_index=False)[["hm", "w", "h"]].sum()
    # Weighted mean within duplicate seq/bin rows; h from aligned-weighted sum.
    # (The raw h column sum is overwritten below.)
    gg["h"] = gg["hm"] / np.maximum(gg["w"], 1e-300)
    dfw = gg[["seq", "bin", "h", "w"]].sort_values(["seq", "bin"]).reset_index(drop=True)
    n_bins = int(len(dfw))
    out["n_core_windows_used"] = n_bins
    out["n_core_bins_used"] = n_bins
    if n_bins < 2:
        return out
    # Recompute weighted summary on the unique bin grid (exact for equal
    # duplicate-bin weights; aligns the denominator with pair/grid units).
    w = dfw["w"].to_numpy(float)
    h = dfw["h"].to_numpy(float)
    wsum = float(w.sum())
    if wsum > 0:
        w = w / wsum
    p = float(np.sum(w * h))
    out["pi_core_dir"] = p
    out["core_sum_consistency_error"] = abs(p - total_mm / total)
    var_w = float(np.sum(w * (h - p) ** 2))
    ind_var = float(np.sum((w * (h - p)) ** 2))
    out["var_w"] = var_w
    out["ind_var"] = ind_var
    if var_w <= 0 or ind_var <= 0:
        return out
    pair_counts, pair_wx = {}, {}
    for lag in SPATIAL_LAGS:
        right = dfw[["seq", "bin", "h", "w"]].copy()
        right["bin"] = right["bin"] - lag
        m = dfw.merge(right, on=["seq", "bin"], how="inner", suffixes=("_i", "_j"))
        pc = int(len(m))
        pair_counts[lag] = pc
        out[f"pair_count_lag{lag}"] = pc
        if pc > 0:
            pair_wx[lag] = float(np.sum(
                m["w_i"] * m["w_j"] * (m["h_i"] - p) * (m["h_j"] - p)))
        else:
            pair_wx[lag] = 0.0
    supported_primary = [l for l in range(1, PRIMARY_LAG_MAX + 1)
                         if pair_counts[l] >= MIN_SPATIAL_PAIRS]
    lag1_frac = float(pair_counts[1] / max(n_bins, 1))
    out["min_pair_count"] = int(min(pair_counts[l] for l in range(1, PRIMARY_LAG_MAX + 1)))
    out["n_supported_lags"] = int(len(supported_primary))
    out["lag1_pair_fraction"] = lag1_frac
    if len(supported_primary) < 5 or lag1_frac < 0.20:
        return out
    out["spatial_status"] = "ok"
    for L in LAG_RANGES:
        hac = ind_var + 2.0 * sum(
            (1.0 - l / (L + 1.0)) * pair_wx[l] for l in range(1, L + 1))
        # PSD guarantee implies hac >= 0; guard only floating-point round-off.
        if hac < 0 and hac > -1e-12 * max(ind_var, 1e-300):
            hac = 0.0
        out[f"var_hac_L{L}"] = hac
        if not np.isfinite(hac) or hac <= 0:
            continue
        wrw = hac / var_w
        deff = hac / ind_var
        beff = min(float(n_bins), 1.0 / wrw) if wrw > 0 else np.nan
        se = float(np.sqrt(hac))
        out[f"wRw_L{L}"] = wrw
        out[f"deff_L{L}"] = deff
        out[f"b_eff_L{L}"] = beff
        out[f"se_dir_L{L}"] = se
        out[f"relative_se_dir_L{L}"] = se / p if p > 0 else np.nan
        out[f"log10_var_dir_L{L}"] = ((se / (p * np.log(10.0))) ** 2
                                      if p > 0 else np.nan)
    # Primary aliases at L=10 Mb.
    out.update(wRw=out["wRw_L10"], deff=out["deff_L10"], b_eff=out["b_eff_L10"],
               se_dir=out["se_dir_L10"], relative_se_dir=out["relative_se_dir_L10"],
               log10_var_dir=out["log10_var_dir_L10"])
    return out

def _mask_reestimated_jackknife(raw: pd.DataFrame, core: pd.DataFrame,
                                fixed_se: float, block_mb: int = 10) -> dict:
    """10 Mb delete-block jackknife with the core threshold re-estimated per deletion.

    Blocks are the original core-containing (sequence, 10 Mb block) units.
    Deleting a block removes all raw windows in that sequence/block, re-runs
    the exact two-compartment core rule on the remaining raw windows, and
    recomputes pi_core.  This is a descriptive mask-selection sensitivity; the
    primary spatial HAC precision remains conditional on the original mask.
    """
    nan = np.nan
    out = dict(mask_reest_n_blocks=0, mask_reest_n_finite_blocks=0,
               mask_reest_jackknife_se=nan, mask_reest_relative_se=nan,
               fixed_block_jackknife_relative_se=(float(fixed_se) / float(core["mm"].sum() / core["aligned"].sum())
                                                  if len(core) and core["aligned"].sum() > 0 and np.isfinite(fixed_se) else nan),
               mask_reest_factor=nan)
    if len(core) == 0 or len(raw) == 0:
        return out
    raw2 = raw.copy()
    raw2["block"] = np.floor(raw2["start"].to_numpy(float) / (block_mb * 1_000_000.0)).astype(np.int64)
    core2 = core.copy()
    core2["block"] = np.floor(core2["start"].to_numpy(float) / (block_mb * 1_000_000.0)).astype(np.int64)
    blocks = sorted(set(zip(core2["seq"].astype(str), core2["block"].astype(int))))
    B = len(blocks)
    out["mask_reest_n_blocks"] = int(B)
    p0 = float(core["mm"].sum() / core["aligned"].sum())
    if B < 2 or not np.isfinite(p0) or p0 <= 0:
        return out
    seq_arr = raw2["seq"].astype(str).to_numpy()
    blk_arr = raw2["block"].to_numpy()
    aligned = raw2["aligned"].to_numpy(float)
    mm = raw2["mm"].to_numpy(float)
    dens = mm / np.maximum(1.0, aligned)
    good = aligned > 10000
    vals = []
    for seq, blk in blocks:
        keep = ~((seq_arr == seq) & (blk_arr == blk))
        good_rem = keep & good
        if not np.any(good_rem):
            vals.append(np.nan)
            continue
        d0 = float(np.median(dens[good_rem]))
        sel = keep & np.isfinite(dens) & (dens <= 2.0 * d0) & (aligned > 0)
        denom = float(aligned[sel].sum())
        vals.append(float(mm[sel].sum() / denom) if denom > 0 else np.nan)
    arr = np.asarray(vals, float)
    fin = arr[np.isfinite(arr)]
    out["mask_reest_n_finite_blocks"] = int(len(fin))
    if len(fin) < 2:
        return out
    var_j = float((len(fin) - 1) / len(fin) * np.sum((fin - np.mean(fin)) ** 2))
    se = float(np.sqrt(max(0.0, var_j)))
    rel = se / p0
    fixed_rel = out["fixed_block_jackknife_relative_se"]
    out["mask_reest_jackknife_se"] = se
    out["mask_reest_relative_se"] = float(rel)
    out["mask_reest_factor"] = (float(rel / fixed_rel)
                                if np.isfinite(fixed_rel) and fixed_rel > 0 else nan)
    return out


def _block_jackknife_check(core: pd.DataFrame, block_mb: int = 10) -> dict:
    d = core[core["aligned"] > 0].copy()
    if len(d) == 0:
        return dict(block_jackknife_se=np.nan, block_jackknife_error=0.0,
                    n_core_blocks=0)
    d["bin"] = np.floor(d["start"].to_numpy(float) / (block_mb * 1_000_000.0)).astype(np.int64)
    a = d.groupby(["seq", "bin"], as_index=False)[["aligned", "mm"]].sum()
    a = a[a["aligned"] > 0].copy()
    B = len(a)
    if B < 2:
        return dict(block_jackknife_se=np.nan, block_jackknife_error=0.0, n_core_blocks=B)
    al = a["aligned"].to_numpy(float)
    mm = a["mm"].to_numpy(float)
    total = al.sum()
    p = mm.sum() / total
    w = al / total
    p_minus = (mm.sum() - mm) / np.maximum(total - al, 1e-300)
    var_j = float((B - 1) / B * np.sum((p_minus - np.mean(p_minus)) ** 2))
    # Independent algebraic path: p_minus = p + (p - p_b) w/(1-w).
    p_b = mm / al
    denom = np.maximum(1.0 - w, 1e-300)
    p_minus_alt = p + (p - p_b) * w / denom
    var_alt = float((B - 1) / B * np.sum((p_minus_alt - np.mean(p_minus_alt)) ** 2))
    return dict(block_jackknife_se=float(np.sqrt(max(0.0, var_j))),
                block_jackknife_error=float(abs(var_j - var_alt)),
                n_core_blocks=int(B))


def _species_window_task(task):
    mask, sp, items, reported_pi = task
    # items are (window_file, pair_id) pairs; retain distinct assembly pairs.
    norm, seen = [], set()
    for it in (items or []):
        if isinstance(it, (tuple, list)):
            path, pair_id = it[0], it[1]
        else:
            path, pair_id = it, "unspecified_pair"
        path = str(path)
        if path in seen:
            continue
        seen.add(path)
        norm.append((path, str(pair_id)))
    norm.sort()
    direction_rows = []
    pi_dirs = []
    for path, pair_id in norm:
        try:
            raw = _read_win(Path(path))
            core = _classify_core(raw)
            st = _spatial_stats(core)
            jk = _block_jackknife_check(core)
            st.update(jk)
            if st["spatial_status"] == "ok":
                mr = _mask_reestimated_jackknife(raw, core, jk["block_jackknife_se"])
            else:
                mr = dict(mask_reest_n_blocks=0, mask_reest_n_finite_blocks=0,
                          mask_reest_jackknife_se=np.nan,
                          mask_reest_relative_se=np.nan,
                          fixed_block_jackknife_relative_se=np.nan,
                          mask_reest_factor=np.nan)
            st.update(mr)
            st.update(mask=mask, species=sp, pair_id=pair_id, window_file=path)
            direction_rows.append(st)
            if np.isfinite(st["pi_core_dir"]):
                pi_dirs.append(float(st["pi_core_dir"]))
        except Exception as exc:
            base = dict(mask=mask, species=sp, pair_id=pair_id, window_file=path,
                        spatial_status=f"read_error:{exc}", pi_core_dir=np.nan,
                        n_core_windows_total=0, n_core_windows_raw=0,
                        n_core_windows_used=0, n_core_bins_used=0,
                        core_aligned_total=0.0, core_sum_consistency_error=np.nan,
                        var_w=np.nan, ind_var=np.nan, wRw=np.nan, deff=np.nan,
                        b_eff=np.nan, se_dir=np.nan, relative_se_dir=np.nan,
                        log10_var_dir=np.nan, min_pair_count=0,
                        n_supported_lags=0, lag1_pair_fraction=np.nan,
                        block_jackknife_se=np.nan, block_jackknife_error=0.0,
                        n_core_blocks=0,
                        mask_reest_n_blocks=0, mask_reest_n_finite_blocks=0,
                        mask_reest_jackknife_se=np.nan, mask_reest_relative_se=np.nan,
                        fixed_block_jackknife_relative_se=np.nan,
                        mask_reest_factor=np.nan,
                        **{f"pair_count_lag{l}": 0 for l in SPATIAL_LAGS})
            for L in LAG_RANGES:
                base.update({f"wRw_L{L}": np.nan, f"deff_L{L}": np.nan,
                             f"b_eff_L{L}": np.nan, f"se_dir_L{L}": np.nan,
                             f"relative_se_dir_L{L}": np.nan,
                             f"log10_var_dir_L{L}": np.nan,
                             f"var_hac_L{L}": np.nan})
            direction_rows.append(base)
    base = dict(mask=mask, species=sp, n_candidate_files=len(norm),
                n_directions=len(direction_rows),
                n_directions_estimable=len(pi_dirs),
                reported_pi_total=float(reported_pi),
                reconstructed_pi_total=float(np.mean(pi_dirs)) if pi_dirs else np.nan,
                window_files="|".join(p for p, _ in norm),
                mapping_status="mapped" if norm else "unmapped")
    species = dict(base)
    if not pi_dirs:
        species.update(precision_status="no_estimable_directions",
                       reconstructed_abs_error=np.nan, n_directions_spatial_ok=0,
                       n_pairs=0, n_pairs_spatial_any=0,
                       b_eff_min=np.nan, b_eff_mean=np.nan, deff_min=np.nan,
                       deff_mean=np.nan, se_within_component=np.nan,
                       direction_se_component=np.nan, between_pair_se_component=np.nan,
                       se_total=np.nan, relative_se_total=np.nan,
                       log10_var_total=np.nan, log10_var_within=np.nan,
                       log10_var_direction=np.nan, log10_var_between_pair=np.nan,
                       direction_range=np.nan,
                       within_pair_direction_range_max=np.nan,
                       max_block_jackknife_error=0.0,
                       max_core_sum_error=np.nan, min_core_pair_count=0,
                       mask_reest_relative_se_max=np.nan,
                       fixed_block_jackknife_relative_se_max=np.nan,
                       mask_reest_factor_max=np.nan,
                       pair_summary_json="[]")
        return species, [], direction_rows
    p_mean = float(np.mean(pi_dirs))
    abs_err = abs(p_mean - float(reported_pi))
    estimable_rows = [r for r in direction_rows
                      if np.isfinite(r.get("pi_core_dir", np.nan))]
    ok_rows = [r for r in estimable_rows if r.get("spatial_status") == "ok"]
    D = len(pi_dirs)
    n_ok = len(ok_rows)
    max_jk_err = max(float(r.get("block_jackknife_error", 0.0)) for r in estimable_rows)
    core_errs = [float(r["core_sum_consistency_error"]) for r in estimable_rows
                 if np.isfinite(r.get("core_sum_consistency_error", np.nan))]
    max_core_err = max(core_errs) if core_errs else np.nan
    min_pairs = min(int(r.get("min_pair_count", 0)) for r in estimable_rows)
    b_effs = [float(r["b_eff"]) for r in ok_rows if np.isfinite(r.get("b_eff", np.nan))]
    deffs = [float(r["deff"]) for r in ok_rows if np.isfinite(r.get("deff", np.nan))]
    species.update(reconstructed_abs_error=float(abs_err),
                   n_directions_spatial_ok=int(n_ok),
                   max_block_jackknife_error=max_jk_err,
                   max_core_sum_error=max_core_err,
                   min_core_pair_count=min_pairs,
                   direction_range=float(np.ptp(pi_dirs)) if len(pi_dirs) > 1 else 0.0)
    if n_ok == 0:
        status = "insufficient_spatial_support"
    elif n_ok == D:
        status = "ok"
    else:
        status = "partial_spatial_support"
    species["precision_status"] = status
    # Group by assembly accession pair. Reciprocal directions within a pair are
    # technical repeats of one genome; distinct pair_ids are distinct assemblies.
    pair_groups = {}
    for r in estimable_rows:
        pair_groups.setdefault(str(r.get("pair_id", "unspecified_pair")), []).append(r)
    pair_rows = []
    pair_means_all, pair_means_supported, pair_within_vars, pair_dir_vars = [], [], [], []
    for pair_id, rows in sorted(pair_groups.items()):
        pv = [float(r["pi_core_dir"]) for r in rows]
        p_pair = float(np.mean(pv))
        pair_means_all.append(p_pair)
        ok_pair = [r for r in rows if r.get("spatial_status") == "ok"]
        if ok_pair:
            within_pair_var = float(max(float(r["se_dir"]) ** 2 for r in ok_pair))
            pair_deff_min = float(min(float(r["deff"]) for r in ok_pair))
            pair_b_eff_min = float(min(float(r["b_eff"]) for r in ok_pair))
            pair_status = ("ok" if len(ok_pair) == len(rows)
                           else "partial_spatial_support")
            pair_means_supported.append(p_pair)
            pair_within_vars.append(within_pair_var)
        else:
            within_pair_var = np.nan
            pair_deff_min = np.nan
            pair_b_eff_min = np.nan
            pair_status = "insufficient_spatial_support"
        direction_half = float((max(pv) - min(pv)) / 2.0) if len(pv) > 1 else 0.0
        pair_dir_var = direction_half ** 2
        pair_dir_vars.append(pair_dir_var)
        pair_total = (within_pair_var + pair_dir_var
                      if np.isfinite(within_pair_var) else np.nan)
        pair_rows.append(dict(
            mask=mask, species=sp, pair_id=pair_id,
            n_directions=len(rows), n_directions_estimable=len(pv),
            n_directions_spatial_ok=len(ok_pair),
            pair_pi_total=p_pair,
            within_pair_genomic_var=within_pair_var,
            within_pair_genomic_se=(float(np.sqrt(within_pair_var))
                                    if np.isfinite(within_pair_var) else np.nan),
            within_pair_direction_half_range=direction_half,
            within_pair_direction_var=pair_dir_var,
            pair_total_proxy_var=pair_total,
            pair_deff_min=pair_deff_min, pair_b_eff_min=pair_b_eff_min,
            pair_precision_status=pair_status,
            window_files="|".join(r["window_file"] for r in rows)))
    species["n_pairs"] = int(len(pair_groups))
    species["n_pairs_spatial_any"] = int(len(pair_within_vars))
    species["pair_summary_json"] = json.dumps([
        {"pair_id": pr["pair_id"], "pair_pi_total": pr["pair_pi_total"],
         "within_pair_genomic_var": pr["within_pair_genomic_var"],
         "within_pair_direction_half_range": pr["within_pair_direction_half_range"],
         "pair_precision_status": pr["pair_precision_status"]}
        for pr in pair_rows], sort_keys=True)
    if n_ok > 0:
        se_vals = np.array([float(r["se_dir"]) for r in ok_rows])
        # Reciprocal directions share the same genome; use the largest
        # supported direction variance (no D^-2 pseudoreplication reduction).
        within_var = float(max(pair_within_vars)) if pair_within_vars else float(np.max(se_vals ** 2))
        # Reciprocal-direction component is within-pair only; do not conflate
        # differences between distinct assembly pairs with direction error.
        direction_var = float(max(pair_dir_vars)) if pair_dir_vars else 0.0
        # Distinct assembly pairs are reported as a separate between-pair
        # component. Use all estimable pair means (not only supported pairs),
        # so unsupported pairs cannot hide known between-pair differences.
        between_pair_var = (float(np.var(pair_means_all, ddof=1))
                            if len(pair_means_all) >= 2 else 0.0)
        proxy_var = within_var + direction_var + between_pair_var
        se_total = float(np.sqrt(max(0.0, proxy_var)))
        mr_rels = [float(r["mask_reest_relative_se"]) for r in ok_rows
                   if np.isfinite(r.get("mask_reest_relative_se", np.nan))]
        fixed_rels = [float(r["fixed_block_jackknife_relative_se"]) for r in ok_rows
                      if np.isfinite(r.get("fixed_block_jackknife_relative_se", np.nan))]
        mr_factors = [float(r["mask_reest_factor"]) for r in ok_rows
                      if np.isfinite(r.get("mask_reest_factor", np.nan))]
        species.update(
            b_eff_min=float(min(b_effs)), b_eff_mean=float(np.mean(b_effs)),
            deff_min=float(min(deffs)), deff_mean=float(np.mean(deffs)),
            mask_reest_relative_se_max=float(max(mr_rels)) if mr_rels else np.nan,
            fixed_block_jackknife_relative_se_max=float(max(fixed_rels)) if fixed_rels else np.nan,
            mask_reest_factor_max=float(max(mr_factors)) if mr_factors else np.nan,
            se_within_component=float(np.sqrt(max(0.0, within_var))),
            direction_se_component=float(np.sqrt(max(0.0, direction_var))),
            between_pair_se_component=float(np.sqrt(max(0.0, between_pair_var))),
            se_total=se_total,
            relative_se_total=float(se_total / p_mean) if p_mean > 0 else np.nan,
            log10_var_total=float((se_total / (p_mean * np.log(10.0))) ** 2) if p_mean > 0 else np.nan,
            log10_var_within=float((np.sqrt(max(0.0, within_var)) / (p_mean * np.log(10.0))) ** 2) if p_mean > 0 else np.nan,
            log10_var_direction=float((np.sqrt(max(0.0, direction_var)) / (p_mean * np.log(10.0))) ** 2) if p_mean > 0 else np.nan,
            log10_var_between_pair=float((np.sqrt(max(0.0, between_pair_var)) / (p_mean * np.log(10.0))) ** 2) if p_mean > 0 else np.nan,
            within_pair_direction_range_max=float(2.0 * np.sqrt(max(0.0, direction_var))),
        )
    else:
        species.update(b_eff_min=np.nan, b_eff_mean=np.nan, deff_min=np.nan,
                       deff_mean=np.nan, se_within_component=np.nan,
                       direction_se_component=np.nan,
                       between_pair_se_component=np.nan, se_total=np.nan,
                       relative_se_total=np.nan, log10_var_total=np.nan,
                       log10_var_within=np.nan, log10_var_direction=np.nan,
                       log10_var_between_pair=np.nan,
                       within_pair_direction_range_max=np.nan,
                       mask_reest_relative_se_max=np.nan,
                       fixed_block_jackknife_relative_se_max=np.nan,
                       mask_reest_factor_max=np.nan)
    return species, pair_rows, direction_rows

def _candidate_map(species_set, windows_dir: Path, qc: pd.DataFrame):
    files = {p.stem: str(p) for p in windows_dir.glob("*.win")}
    out = {sp: [] for sp in species_set}
    for row in qc.itertuples(index=False):
        sp = row.species
        if sp not in out:
            continue
        pair_id = str(row.pair_id)
        parts = pair_id.split("__")
        keys = ([f"{parts[0]}_vs_{parts[1]}", f"{parts[1]}_vs_{parts[0]}"]
                if len(parts) == 2 else [pair_id.replace("__", "_vs_")])
        for key in keys:
            if key in files and files[key] not in [x[0] for x in out[sp]]:
                out[sp].append((files[key], pair_id))
    return out

def _summarize_vector(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return dict(n=0)
    med = float(np.median(x))
    q25, q75 = np.quantile(x, [0.25, 0.75])
    return dict(n=int(len(x)), mean=float(np.mean(x)),
                sd=float(np.std(x, ddof=1)) if len(x) > 1 else np.nan,
                iqr=float(q75 - q25), mad=float(np.median(np.abs(x - med))),
                min=float(np.min(x)), max=float(np.max(x)),
                range=float(np.max(x) - np.min(x)),
                max_over_min=float(np.max(x) / np.min(x)) if np.min(x) > 0 else np.nan)


def _concentration(df, mask, design):
    rows = []
    for spec in design["empirical_concentration"]["nonoverlapping_census_bins"]:
        lo = float(spec["low"]); hi = spec["high"]
        sel = df.nc.to_numpy(float) >= lo
        label = f"[{lo:g},{hi:g})" if hi is not None else f"[{lo:g},inf)"
        if hi is not None:
            sel &= df.nc.to_numpy(float) < float(hi)
        sub = df.loc[sel]
        if len(sub):
            s = _summarize_vector(np.log10(sub.pi_total.to_numpy(float)))
            a = _summarize_vector(sub.pi_total.to_numpy(float))
            rows.append(dict(mask=mask, group_type="bin", label=label, low=lo, high=hi,
                             n=int(len(sub)), exploratory=bool(len(sub) < 10),
                             log10_mean=s["mean"], log10_sd=s["sd"], log10_iqr=s["iqr"],
                             log10_mad=s["mad"], log10_min=s["min"], log10_max=s["max"],
                             log10_range=s["range"], pi_mean=a["mean"], pi_sd=a["sd"],
                             pi_min=a["min"], pi_max=a["max"], pi_range=a["range"],
                             pi_cv=(a["sd"] / a["mean"] if a["mean"] > 0 else np.nan),
                             pi_max_over_mean=(a["max"] / a["mean"] if a["mean"] > 0 else np.nan),
                             max_over_min=a["max_over_min"]))
    for th in design["empirical_concentration"]["cumulative_census_thresholds"]:
        th = float(th); sel = df.nc.to_numpy(float) >= th
        sub = df.loc[sel]
        if len(sub):
            s = _summarize_vector(np.log10(sub.pi_total.to_numpy(float)))
            a = _summarize_vector(sub.pi_total.to_numpy(float))
            rows.append(dict(mask=mask, group_type="cumulative", label=f"Nc>={th:g}",
                             low=th, high=np.nan, n=int(len(sub)),
                             exploratory=bool(len(sub) < 10),
                             log10_mean=s["mean"], log10_sd=s["sd"], log10_iqr=s["iqr"],
                             log10_mad=s["mad"], log10_min=s["min"], log10_max=s["max"],
                             log10_range=s["range"], pi_mean=a["mean"], pi_sd=a["sd"],
                             pi_min=a["min"], pi_max=a["max"], pi_range=a["range"],
                             pi_cv=(a["sd"] / a["mean"] if a["mean"] > 0 else np.nan),
                             pi_max_over_mean=(a["max"] / a["mean"] if a["mean"] > 0 else np.nan),
                             max_over_min=a["max_over_min"]))
    return rows


def _measurement_variance(primary_mask, precision, conc):
    full = precision[precision["precision_status"] == "ok"].set_index(["mask", "species"])
    anyp = precision[precision["precision_status"].isin(["ok", "partial_spatial_support"])].set_index(["mask", "species"])
    rows = []
    for _, r in conc.iterrows():
        dfm = primary_mask[primary_mask["mask"] == r["mask"]]
        if r["group_type"] == "bin":
            lo = float(r["low"]); hi = r["high"]
            sel = dfm.nc.to_numpy(float) >= lo
            if np.isfinite(hi):
                sel &= dfm.nc.to_numpy(float) < float(hi)
        else:
            sel = dfm.nc.to_numpy(float) >= float(r["low"])
        sub = dfm.loc[sel]
        if len(sub) < 2:
            continue
        obs_var = float(np.var(np.log10(sub.pi_total.to_numpy(float)), ddof=1))
        def collect(table):
            vals_t, vals_w, vals_d, vals_b, vals_proxy = [], [], [], [], []
            for sp in sub.species:
                key = (r["mask"], sp)
                if key in table.index:
                    rowp = table.loc[key]
                    if np.isfinite(rowp["log10_var_total"]):
                        vals_t.append(float(rowp["log10_var_total"]))
                        vals_w.append(float(rowp["log10_var_within"]))
                        vals_d.append(float(rowp["log10_var_direction"]))
                        vb = rowp.get("log10_var_between_pair", np.nan)
                        vals_b.append(float(vb) if np.isfinite(vb) else 0.0)
                        vals_proxy.append(float(rowp.get("log10_var_total", np.nan)))
            return vals_t, vals_w, vals_d, vals_b
        ft, fw, fd, fb = collect(full)
        at, aw, ad, ab = collect(anyp)
        cov_full = len(ft) / len(sub)
        cov_any = len(at) / len(sub)
        mean_ft = float(np.mean(ft)) if ft else np.nan
        mean_at = float(np.mean(at)) if at else np.nan
        mean_aw = float(np.mean(aw)) if aw else np.nan
        mean_ad = float(np.mean(ad)) if ad else np.nan
        mean_ab = float(np.mean(ab)) if ab else np.nan
        lat_full = (float(np.sqrt(max(0.0, obs_var - mean_ft)))
                    if ft and cov_full >= 0.70 else np.nan)
        lat_any = (float(np.sqrt(max(0.0, obs_var - mean_at)))
                   if at and cov_any >= 0.70 else np.nan)
        rows.append(dict(
            mask=r["mask"], group_type=r["group_type"], label=r["label"],
            n=int(len(sub)), observed_log_var=obs_var,
            observed_log_sd=float(np.sqrt(obs_var)),
            n_full_precision_species=len(ft), full_precision_coverage=cov_full,
            mean_measurement_var_full=mean_ft,
            latent_between_species_sd_full=lat_full,
            n_any_precision_species=len(at), any_precision_coverage=cov_any,
            mean_measurement_var_partial=mean_at,
            mean_measurement_var_partial_within=mean_aw,
            mean_measurement_var_partial_direction=mean_ad,
            mean_measurement_var_partial_between_pair=mean_ab,
            latent_between_species_sd_partial=lat_any,
            exploratory=bool(len(sub) < 10)))
    return pd.DataFrame(rows)


def _linear_fit(x, y):
    X = np.column_stack([np.ones(len(x)), x])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    res = y - X @ b
    return float(b[0]), float(b[1]), res


def _null_concentration(g, gc):
    rows = []
    rng = np.random.default_rng(BOOT_SEED)
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        nc = df.nc.to_numpy(float)
        x = np.log10(nc)
        y = np.log10(df.pi_total.to_numpy(float))
        low_sel = (nc >= 1e7) & (nc < 1e9)
        low_x = x[low_sel]; low_y = y[low_sel]
        a_low, b_low, low_resid = _linear_fit(low_x, low_y)
        sigma_low_raw = float(np.std(low_y, ddof=1)) if len(low_y) > 1 else np.nan
        sigma_low_resid = float(np.std(low_resid, ddof=1)) if len(low_resid) > 1 else np.nan
        for glabel, sel in (("Nc>=1e9", nc >= 1e9), ("Nc>=1e10", nc >= 1e10)):
            hx = x[sel]; hy = y[sel]
            n = len(hy)
            raw_sd = float(np.std(hy, ddof=1)) if n > 1 else np.nan
            res_high = hy - (a_low + b_low * hx)
            resid_sd = float(np.std(res_high, ddof=1)) if n > 1 else np.nan
            dfree = n - 1
            def p_lower(sig):
                if n <= 1 or not np.isfinite(raw_sd) or raw_sd <= 0 or not np.isfinite(sig) or sig <= 0:
                    return np.nan
                obs = resid_sd if sig == sigma_low_resid and False else None
                return np.nan
            # Gaussian grid diagnostics using raw SD.
            p_grid = {}
            for sig0 in NULL_SIGMAS:
                p_grid[sig0] = (float(chi2.cdf(dfree * raw_sd * raw_sd / (sig0 * sig0), dfree))
                                if n > 1 and np.isfinite(raw_sd) else np.nan)
            req_raw = (float(raw_sd * np.sqrt(dfree / chi2.ppf(0.05, dfree)))
                       if n > 1 and np.isfinite(raw_sd) else np.nan)
            p_emp = (float(chi2.cdf(dfree * resid_sd * resid_sd / (sigma_low_resid * sigma_low_resid), dfree))
                     if n > 1 and np.isfinite(resid_sd) and sigma_low_resid > 0 else np.nan)
            req_emp = (float(resid_sd * np.sqrt(dfree / chi2.ppf(0.05, dfree)))
                       if n > 1 and np.isfinite(resid_sd) else np.nan)
            row = dict(mask=mask, group=glabel, n=n,
                       observed_sd_log10_raw=raw_sd,
                       low_group="[1e7,1e9)", n_low=int(low_sel.sum()),
                       low_sd_log10_raw=sigma_low_raw,
                       low_trend_slope=b_low, low_trend_intercept=a_low,
                       low_residual_sd=sigma_low_resid,
                       high_residual_sd=resid_sd,
                       p_le_empirical_trend=p_emp,
                       required_sigma_empirical_alpha05=req_emp,
                       exploratory=bool(n < 10),
                       **{f"p_gaussian_sigma_{s:.2f}": p_grid[s] for s in NULL_SIGMAS},
                       gaussian_required_sigma_alpha05=req_raw,
                       bootstrap_B=BOOT_B, bootstrap_seed=BOOT_SEED)
            # Bootstrap raw and residual variance ratios against [1e7,1e9).
            # The residual bootstrap refits the lower-census trend in every
            # replicate (both high and low groups resampled); the old
            # fixed-trend interval is retained only as a reference column.
            if n > 1 and len(low_y) > 1:
                point_raw = float(np.var(hy, ddof=1) / np.var(low_y, ddof=1)) if np.var(low_y, ddof=1) > 0 else np.nan
                point_res = float(np.var(res_high, ddof=1) / np.var(low_resid, ddof=1)) if np.var(low_resid, ddof=1) > 0 else np.nan
                idx_h = rng.integers(0, n, (BOOT_B, n))
                idx_l = rng.integers(0, len(low_y), (BOOT_B, len(low_y)))
                vh_raw = np.var(hy[idx_h], axis=1, ddof=1)
                vl_raw = np.var(low_y[idx_l], axis=1, ddof=1)
                # Fixed-trend reference distribution.
                vh_res_fixed = np.var(res_high[idx_h], axis=1, ddof=1)
                vl_res_fixed = np.var(low_resid[idx_l], axis=1, ddof=1)
                with np.errstate(divide="ignore", invalid="ignore"):
                    rr = vh_raw / vl_raw
                    rres_fixed = vh_res_fixed / vl_res_fixed
                # Refit lower trend in each resample; resample high group too.
                rres_refit = np.empty(BOOT_B, dtype=float)
                for b in range(BOOT_B):
                    xb = low_x[idx_l[b]]
                    yb = low_y[idx_l[b]]
                    Xb = np.column_stack([np.ones(len(xb)), xb])
                    bb = np.linalg.lstsq(Xb, yb, rcond=None)[0]
                    lr_b = yb - Xb @ bb
                    hxb = hx[idx_h[b]]
                    hyb = hy[idx_h[b]]
                    hr_b = hyb - (bb[0] + bb[1] * hxb)
                    vl_b = float(np.var(lr_b, ddof=1))
                    vh_b = float(np.var(hr_b, ddof=1))
                    rres_refit[b] = (vh_b / vl_b) if vl_b > 0 else np.nan
                row.update(var_ratio_raw=point_raw,
                           var_ratio_raw_ci_low=float(np.nanquantile(rr, 0.025)),
                           var_ratio_raw_ci_high=float(np.nanquantile(rr, 0.975)),
                           var_ratio_residual=point_res,
                           var_ratio_residual_ci_low=float(np.nanquantile(rres_refit, 0.025)),
                           var_ratio_residual_ci_high=float(np.nanquantile(rres_refit, 0.975)),
                           var_ratio_residual_ci_low_trend_fixed=float(np.nanquantile(rres_fixed, 0.025)),
                           var_ratio_residual_ci_high_trend_fixed=float(np.nanquantile(rres_fixed, 0.975)),
                           residual_bootstrap_trend="lower_census_trend_refit_each_resample")
            rows.append(row)
    return pd.DataFrame(rows)


def _trend_fit_stats(df: pd.DataFrame, low_mask: np.ndarray, high_mask: np.ndarray) -> dict:
    """Fit empirical lower-census linear trend and high-group residual diagnostics."""
    x = np.log10(df["nc"].to_numpy(float))
    y = np.log10(df["pi_total"].to_numpy(float))
    low_mask = np.asarray(low_mask, bool)
    high_mask = np.asarray(high_mask, bool)
    if low_mask.sum() < 3 or high_mask.sum() < 2:
        return dict(n_low=int(low_mask.sum()), n_high=int(high_mask.sum()),
                    slope_logNc=np.nan, intercept=np.nan,
                    low_resid_sd=np.nan, high_resid_sd=np.nan,
                    p_le_empirical_trend=np.nan,
                    required_sigma_alpha05=np.nan,
                    raw_high_sd=(float(np.std(y[high_mask], ddof=1))
                                 if high_mask.sum() > 1 else np.nan))
    a, b, low_res = _linear_fit(x[low_mask], y[low_mask])
    high_res = y[high_mask] - (a + b * x[high_mask])
    s_lo = float(np.std(low_res, ddof=1))
    s_hi = float(np.std(high_res, ddof=1))
    dfree = int(high_mask.sum()) - 1
    p = (float(chi2.cdf(dfree * s_hi * s_hi / (s_lo * s_lo), dfree))
         if dfree > 0 and s_lo > 0 and np.isfinite(s_hi) else np.nan)
    req = (float(s_hi * np.sqrt(dfree / chi2.ppf(0.05, dfree)))
           if dfree > 0 and np.isfinite(s_hi) else np.nan)
    return dict(n_low=int(low_mask.sum()), n_high=int(high_mask.sum()),
                slope_logNc=float(b), intercept=float(a),
                low_resid_sd=s_lo, high_resid_sd=s_hi,
                p_le_empirical_trend=p, required_sigma_alpha05=req,
                raw_high_sd=float(np.std(y[high_mask], ddof=1)))


def _clade_matched_null(g, gc):
    rows = []
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        high = df["nc"].to_numpy(float) >= 1e9
        clades = sorted(df.loc[high, "clade"].dropna().unique())
        low = ((df["nc"].to_numpy(float) >= 1e7) &
               (df["nc"].to_numpy(float) < 1e9) &
               df["clade"].isin(clades).to_numpy())
        st = _trend_fit_stats(df, low, high)
        hc = df.loc[high, "clade"].value_counts().to_dict()
        lc = df.loc[low, "clade"].value_counts().to_dict()
        rows.append(dict(mask=mask, comparator="clade_matched_Birds_Fish",
                         clades="|".join(clades),
                         low_clade_counts=json.dumps(lc, sort_keys=True),
                         high_clade_counts=json.dumps(hc, sort_keys=True), **st,
                         note="lower [1e7,1e9) restricted to clades represented at high census; unweighted composition is imbalanced and exploratory"))
        # Clade-proportion-reweighted sensitivity: reweight lower taxa so the
        # lower clade totals match the high-census clade proportions.
        if high.sum() > 0 and low.sum() > 0:
            x = np.log10(df["nc"].to_numpy(float))
            y = np.log10(df["pi_total"].to_numpy(float))
            high_props = df.loc[high, "clade"].value_counts(normalize=True)
            low_counts = df.loc[low, "clade"].value_counts()
            w_low = np.zeros(int(low.sum()), float)
            low_clades = df.loc[low, "clade"].to_numpy()
            for j, cl in enumerate(low_clades):
                if cl in high_props.index and low_counts.get(cl, 0) > 0:
                    w_low[j] = float(high_props[cl] / low_counts[cl])
            if w_low.sum() > 0:
                w_low = w_low / w_low.sum()
                X = np.column_stack([np.ones(int(low.sum())), x[low]])
                sw = np.sqrt(w_low)
                b = np.linalg.lstsq(X * sw[:, None], y[low] * sw, rcond=None)[0]
                low_res_w = y[low] - X @ b
                s_lo_w = float(np.sqrt(np.sum(w_low * low_res_w ** 2) /
                                       max(1e-300, 1.0 - np.sum(w_low ** 2))))
                high_res_w = y[high] - (b[0] + b[1] * x[high])
                s_hi_w = float(np.std(high_res_w, ddof=1))
                dfree = int(high.sum()) - 1
                p_w = (float(chi2.cdf(dfree * s_hi_w * s_hi_w /
                                      (s_lo_w * s_lo_w), dfree))
                       if dfree > 0 and s_lo_w > 0 else np.nan)
                req_w = (float(s_hi_w * np.sqrt(dfree / chi2.ppf(0.05, dfree)))
                         if dfree > 0 else np.nan)
                rows.append(dict(
                    mask=mask, comparator="clade_proportion_reweighted",
                    clades="|".join(clades),
                    low_clade_counts=json.dumps(lc, sort_keys=True),
                    high_clade_counts=json.dumps(hc, sort_keys=True),
                    n_low=int(low.sum()), n_high=int(high.sum()),
                    slope_logNc=float(b[1]), intercept=float(b[0]),
                    low_resid_sd=s_lo_w, high_resid_sd=s_hi_w,
                    p_le_empirical_trend=p_w, required_sigma_alpha05=req_w,
                    raw_high_sd=float(np.std(y[high], ddof=1)),
                    note="lower comparator reweighted to high-census Bird/Fish proportions; exploratory composition qualification"))
    return pd.DataFrame(rows)

def _source_sensitivity(g, gc):
    rows = []
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        high = df["nc"].to_numpy(float) >= 1e9
        low_all = ((df["nc"].to_numpy(float) >= 1e7) &
                   (df["nc"].to_numpy(float) < 1e9))
        high_groups = sorted(df.loc[high, "census_source_group"].dropna().unique())
        counts = df.loc[high, "census_source_group"].value_counts().to_dict()
        low_match = low_all & df["census_source_group"].isin(high_groups).to_numpy()
        low_counts_match = df.loc[low_match, "census_source_group"].value_counts().to_dict()
        st = _trend_fit_stats(df, low_match, high)
        rows.append(dict(mask=mask, analysis="lower_matched_high_source_groups",
                         excluded_source_group="", source_groups="|".join(high_groups),
                         high_source_counts=json.dumps(counts, sort_keys=True),
                         low_source_counts=json.dumps(low_counts_match, sort_keys=True), **st,
                         note="lower [1e7,1e9) restricted to census source groups represented at high census; exploratory"))
        for grp in high_groups:
            low_ex = low_all & (df["census_source_group"].to_numpy() != grp)
            st2 = _trend_fit_stats(df, low_ex, high)
            rows.append(dict(mask=mask, analysis="leave_one_high_source_group_out_lower",
                             excluded_source_group=grp,
                             source_groups="|".join(high_groups),
                             high_source_counts=json.dumps(counts, sort_keys=True), **st2,
                             note="lower comparator leaves out one high-census source group; exploratory"))
        for grp in sorted(df.loc[low_all, "census_source_group"].dropna().unique()):
            low_ex = low_all & (df["census_source_group"].to_numpy() != grp)
            st2 = _trend_fit_stats(df, low_ex, high)
            rows.append(dict(mask=mask, analysis="leave_one_lower_source_group_out",
                             excluded_source_group=grp,
                             source_groups="|".join(high_groups),
                             high_source_counts=json.dumps(counts, sort_keys=True), **st2,
                             note="lower comparator leaves out one lower source group; exploratory"))
    return pd.DataFrame(rows)


def _interval_sensitivity(g, gc):
    intervals = s1.build_census_intervals(g)
    rec = intervals.set_index("species")
    rows = []
    for mask, df0 in (("legacy_primary", g), ("current_paf_matched", gc)):
        point_high = df0["nc"].to_numpy(float) >= 1e9
        point_high10 = df0["nc"].to_numpy(float) >= 1e10
        for endpoint in ("point", "low", "high"):
            df = df0.copy()
            matched = df["species"].isin(rec.index).to_numpy()
            if endpoint != "point" and matched.any():
                vals = rec.loc[df.loc[matched, "species"], endpoint].to_numpy(float)
                df.loc[matched, "nc"] = vals
            ncv = df["nc"].to_numpy(float)
            high = ncv >= 1e9
            high10 = ncv >= 1e10
            low = (ncv >= 1e7) & (ncv < 1e9)
            st_all = _trend_fit_stats(df, low, high)
            clades = sorted(df.loc[high, "clade"].dropna().unique())
            low_clade = low & df["clade"].isin(clades).to_numpy()
            st_clade = _trend_fit_stats(df, low_clade, high)
            lp = np.log10(df["pi_total"].to_numpy(float))
            high_interval = matched & high
            high10_interval = matched & high10
            high_species_interval = "|".join(df.loc[high_interval, "species"].tolist())
            rows.append(dict(
                mask=mask, endpoint=endpoint, n=int(len(df)),
                n_intervals=int(len(intervals)),
                n_intervals_matched=int(matched.sum()),
                n_high_1e9=int(high.sum()), n_high_1e10=int(high10.sum()),
                n_high_1e9_with_interval=int(high_interval.sum()),
                n_high_1e10_with_interval=int(high10_interval.sum()),
                high_1e9_interval_coverage=(float(high_interval.sum() / max(high.sum(), 1))),
                high_interval_species=high_species_interval,
                n_high_membership_changed_1e9=int(np.sum(high != point_high)),
                n_high_membership_changed_1e10=int(np.sum(high10 != point_high10)),
                high1e9_log10_sd=(float(np.std(lp[high], ddof=1)) if high.sum() > 1 else np.nan),
                high1e10_log10_sd=(float(np.std(lp[high10], ddof=1)) if high10.sum() > 1 else np.nan),
                n_lower_all=int(low.sum()), n_lower_clade_matched=int(low_clade.sum()),
                all_lower_slope_logNc=st_all["slope_logNc"],
                all_lower_low_resid_sd=st_all["low_resid_sd"],
                all_lower_high_resid_sd=st_all["high_resid_sd"],
                all_lower_p_le_empirical_trend=st_all["p_le_empirical_trend"],
                all_lower_required_sigma_alpha05=st_all["required_sigma_alpha05"],
                clade_matched_low_resid_sd=st_clade["low_resid_sd"],
                clade_matched_high_resid_sd=st_clade["high_resid_sd"],
                clade_matched_p_le_empirical_trend=st_clade["p_le_empirical_trend"],
                clade_matched_required_sigma_alpha05=st_clade["required_sigma_alpha05"],
                note="documented 89-interval endpoint substitution; exploratory sensitivity, not a causal census correction"))
    return pd.DataFrame(rows), intervals


def _required_compensation(null, clade_matched, source):
    rows = []
    def add(mask, comparator, n_low, n_high, low_sd, high_sd, p, req):
        if not np.isfinite(low_sd) or not np.isfinite(high_sd):
            return
        missing_var = max(0.0, float(low_sd) ** 2 - float(high_sd) ** 2)
        extra_sd = float(np.sqrt(missing_var))
        rows.append(dict(
            mask=mask, comparator=comparator, n_low=int(n_low), n_high=int(n_high),
            lower_resid_sd=float(low_sd), high_resid_sd=float(high_sd),
            variance_ratio_high_low=(float(high_sd) ** 2 / float(low_sd) ** 2
                                     if float(low_sd) > 0 else np.nan),
            p_le_empirical_trend=float(p) if np.isfinite(p) else np.nan,
            required_sigma_alpha05=float(req) if np.isfinite(req) else np.nan,
            missing_log10_variance=missing_var,
            required_additional_log10_sd=extra_sd,
            multiplicative_factor=float(10.0 ** extra_sd),
            interpretation="model-relative additional log10 dispersion needed to match the empirical lower comparator; not biological calibration or mechanism evidence"))
    for _, r in null.iterrows():
        add(r["mask"], "all_lower_all_clades", r["n_low"], r["n"],
            r["low_residual_sd"], r["high_residual_sd"],
            r["p_le_empirical_trend"], r["required_sigma_empirical_alpha05"])
    for _, r in clade_matched.iterrows():
        add(r["mask"], str(r["comparator"]), r["n_low"], r["n_high"],
            r["low_resid_sd"], r["high_resid_sd"],
            r["p_le_empirical_trend"], r["required_sigma_alpha05"])
    for _, r in source[source["analysis"] == "lower_matched_high_source_groups"].iterrows():
        add(r["mask"], "source_matched_high_groups", r["n_low"], r["n_high"],
            r["low_resid_sd"], r["high_resid_sd"],
            r["p_le_empirical_trend"], r["required_sigma_alpha05"])
    return pd.DataFrame(rows)


def _clade_sensitivity(g, gc):
    rows = []
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        h = df[df.nc.to_numpy(float) >= 1e9].copy()
        if len(h) == 0:
            continue
        def add(analysis, sub, note=""):
            if len(sub) == 0:
                return
            s = _summarize_vector(np.log10(sub.pi_total.to_numpy(float)))
            a = _summarize_vector(sub.pi_total.to_numpy(float))
            rows.append(dict(mask=mask, analysis=analysis, n=int(len(sub)),
                             log10_sd=s["sd"], pi_sd=a["sd"],
                             pi_cv=(a["sd"] / a["mean"] if a["mean"] > 0 else np.nan),
                             note=note))
        add("all_high_census", h)
        for clade, sub in h.groupby("clade"):
            if len(sub) >= 2:
                add(f"within_{clade}", sub)
        for clade in sorted(h.clade.unique()):
            sub = h[h.clade != clade]
            add(f"leave_out_{clade}", sub, f"excluded {clade}")
        if len(h) > 1:
            vals = []
            for i in range(len(h)):
                sub = h.drop(h.index[i])
                vals.append(float(np.std(np.log10(sub.pi_total.to_numpy(float)), ddof=1)))
            rows.append(dict(mask=mask, analysis="leave_one_taxon_out_range",
                             n=int(len(h)), log10_sd_min=float(min(vals)),
                             log10_sd_max=float(max(vals)),
                             note="range of log10 SD excluding one high-census taxon"))
    return pd.DataFrame(rows)


def _covariate_sensitivity(g, gc):
    rows = []
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        d = df.copy()
        d["logNc"] = np.log10(d.nc.to_numpy(float))
        d["logPi"] = np.log10(d.pi_total.to_numpy(float))
        if "mass_g" in d.columns:
            mass = pd.to_numeric(d.mass_g, errors="coerce")
            d["logMass"] = np.where(mass > 0, np.log10(mass), np.nan)
        else:
            d["logMass"] = np.nan
        low = d[(d.nc >= 1e7) & (d.nc < 1e9)].dropna(subset=["logPi", "logNc", "logMass"]).copy()
        high = d[d.nc >= 1e9].dropna(subset=["logPi", "logNc", "logMass"]).copy()
        if len(low) >= 5 and len(high) >= 2:
            Xlow = pd.get_dummies(low[["logNc", "logMass", "clade"]], columns=["clade"], drop_first=True)
            Xhigh = pd.get_dummies(high[["logNc", "logMass", "clade"]], columns=["clade"], drop_first=True)
            Xhigh = Xhigh.reindex(columns=Xlow.columns, fill_value=0.0)
            Xl = np.column_stack([np.ones(len(Xlow)), Xlow.to_numpy(float)])
            Xh = np.column_stack([np.ones(len(Xhigh)), Xhigh.to_numpy(float)])
            b = np.linalg.lstsq(Xl, low.logPi.to_numpy(float), rcond=None)[0]
            low_res = low.logPi.to_numpy(float) - Xl @ b
            high_res = high.logPi.to_numpy(float) - Xh @ b
            s_lo = float(np.std(low_res, ddof=1)) if len(low_res) > 1 else np.nan
            s_hi = float(np.std(high_res, ddof=1)) if len(high_res) > 1 else np.nan
            dfree = len(high_res) - 1
            p = (float(chi2.cdf(dfree * s_hi * s_hi / (s_lo * s_lo), dfree))
                 if dfree > 0 and s_lo > 0 and np.isfinite(s_hi) else np.nan)
            hx = np.log10(high.nc.to_numpy(float))
            if len(high_res) > 1:
                Xhr = np.column_stack([np.ones(len(high_res)), hx])
                bhr = np.linalg.lstsq(Xhr, high_res, rcond=None)[0]
                pred_hr = Xhr @ bhr
                ss_tot_hr = float(np.sum((high_res - high_res.mean()) ** 2))
                ss_res_hr = float(np.sum((high_res - pred_hr) ** 2))
                hr_r2 = 1.0 - ss_res_hr / ss_tot_hr if ss_tot_hr > 0 else np.nan
                hr_slope = float(bhr[1])
            else:
                hr_r2 = hr_slope = np.nan
            rows.append(dict(mask=mask, model="logNc+logMass+clade",
                             n_low=int(len(low)), n_high=int(len(high)),
                             n_low_total=int(((d.nc >= 1e7) & (d.nc < 1e9)).sum()),
                             n_high_total=int((d.nc >= 1e9).sum()),
                             slope_logNc=float(b[1]), slope_logMass=float(b[2]),
                             low_resid_sd=s_lo, high_resid_sd=s_hi,
                             p_le_high_resid=p,
                             required_sigma_alpha05=(float(s_hi * np.sqrt(dfree / chi2.ppf(0.05, dfree)))
                                                     if dfree > 0 and np.isfinite(s_hi) else np.nan),
                             high_resid_mean=float(np.mean(high_res)) if len(high_res) else np.nan,
                             high_resid_median=float(np.median(high_res)) if len(high_res) else np.nan,
                             high_resid_n_negative=int(np.sum(high_res < 0)),
                             high_resid_n=int(len(high_res)),
                             high_resid_slope_logNc=hr_slope,
                             high_resid_census_r2=hr_r2,
                             note="proxy analysis; mass/clade are not independent demography or mutation-rate calibration; high residual SD also reflects systematic extrapolation (all high residuals negative; census explains high residual variance)"))
    # Unadjusted linear trend comparison.
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        low = df[(df.nc >= 1e7) & (df.nc < 1e9)]
        high = df[df.nc >= 1e9]
        xl = np.log10(low.nc.to_numpy(float)); yl = np.log10(low.pi_total.to_numpy(float))
        xh = np.log10(high.nc.to_numpy(float)); yh = np.log10(high.pi_total.to_numpy(float))
        a, b, low_res = _linear_fit(xl, yl)
        high_res = yh - (a + b * xh)
        s_lo = float(np.std(low_res, ddof=1)); s_hi = float(np.std(high_res, ddof=1))
        dfree = len(high_res) - 1
        p = (float(chi2.cdf(dfree * s_hi * s_hi / (s_lo * s_lo), dfree))
             if dfree > 0 and s_lo > 0 else np.nan)
        if len(high_res) > 1:
            Xhr = np.column_stack([np.ones(len(high_res)), xh])
            bhr = np.linalg.lstsq(Xhr, high_res, rcond=None)[0]
            pred_hr = Xhr @ bhr
            ss_tot_hr = float(np.sum((high_res - high_res.mean()) ** 2))
            ss_res_hr = float(np.sum((high_res - pred_hr) ** 2))
            hr_r2 = 1.0 - ss_res_hr / ss_tot_hr if ss_tot_hr > 0 else np.nan
            hr_slope = float(bhr[1])
        else:
            hr_r2 = hr_slope = np.nan
        rows.append(dict(mask=mask, model="logNc_only", n_low=int(len(low)),
                         n_high=int(len(high)), n_low_total=int(len(low)),
                         n_high_total=int(len(high)), slope_logNc=float(b),
                         slope_logMass=np.nan, low_resid_sd=s_lo,
                         high_resid_sd=s_hi, p_le_high_resid=p,
                         required_sigma_alpha05=(float(s_hi * np.sqrt(dfree / chi2.ppf(0.05, dfree)))
                                                 if dfree > 0 else np.nan),
                         high_resid_mean=float(np.mean(high_res)) if len(high_res) else np.nan,
                         high_resid_median=float(np.median(high_res)) if len(high_res) else np.nan,
                         high_resid_n_negative=int(np.sum(high_res < 0)),
                         high_resid_n=int(len(high_res)),
                         high_resid_slope_logNc=hr_slope,
                         high_resid_census_r2=hr_r2,
                         note="empirical linear growth trend; high residuals show systematic extrapolation"))
    return pd.DataFrame(rows)


def _precision_scaling(g, gc, species):
    rows = []
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        sp = species[(species["mask"] == mask) &
                     (species["precision_status"] == "ok")][["species", "b_eff_min", "relative_se_total"]]
        d = df.merge(sp, on="species", how="inner")
        d = d[d["relative_se_total"].notna() & d["b_eff_min"].notna()].copy()
        d["logNc"] = np.log10(d.nc.to_numpy(float))
        d["logAligned"] = np.log10(np.maximum(1.0, pd.to_numeric(d.aligned, errors="coerce")))
        mass = pd.to_numeric(d.mass_g, errors="coerce")
        d["logMass"] = np.where(mass > 0, np.log10(mass), np.nan)
        d["ratio_core"] = pd.to_numeric(d.ratio_core, errors="coerce")
        d["ts_core"] = pd.to_numeric(d.ts_core, errors="coerce")
        models = [
            ("census", ["logNc"]),
            ("census+genome_length_proxy+mass+clade", ["logNc", "logAligned", "logMass", "clade"]),
            ("census+genome_length_proxy+mass+clade+mut_spectrum", ["logNc", "logAligned", "logMass", "clade", "ratio_core", "ts_core"]),
        ]
        for response in ("log10_relative_se_total", "log10_b_eff_min"):
            d["resp"] = np.log10(d.relative_se_total if response.startswith("log10_relative") else d.b_eff_min)
            for model_name, cols in models:
                dd = d.dropna(subset=["resp", "logNc"]).copy()
                if "logMass" in cols:
                    dd = dd.dropna(subset=["logMass"])
                if "ratio_core" in cols:
                    dd = dd.dropna(subset=["ratio_core", "ts_core"])
                if len(dd) < 10:
                    rows.append(dict(mask=mask, response=response, model=model_name,
                                     n=int(len(dd)), r2=np.nan, coefficients_json="{}",
                                     note="insufficient complete cases"))
                    continue
                parts = [pd.DataFrame({"const": 1.0, "logNc": dd.logNc.to_numpy(float)})]
                if "logAligned" in cols:
                    parts.append(pd.DataFrame({"logAligned": dd.logAligned.to_numpy(float)}))
                if "logMass" in cols:
                    parts.append(pd.DataFrame({"logMass": dd.logMass.to_numpy(float)}))
                if "clade" in cols:
                    dums = pd.get_dummies(dd["clade"], prefix="clade", drop_first=True, dtype=float)
                    parts.append(dums.reset_index(drop=True))
                if "ratio_core" in cols:
                    parts.append(pd.DataFrame({"ratio_core": dd.ratio_core.to_numpy(float),
                                               "ts_core": dd.ts_core.to_numpy(float)}))
                Xdf = pd.concat(parts, axis=1)
                X = Xdf.to_numpy(float)
                y = dd.resp.to_numpy(float)
                b = np.linalg.lstsq(X, y, rcond=None)[0]
                pred = X @ b
                ss_res = float(np.sum((y - pred) ** 2))
                ss_tot = float(np.sum((y - y.mean()) ** 2))
                r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
                coefs = {str(k): float(v) for k, v in zip(list(Xdf.columns), b)}
                rows.append(dict(mask=mask, response=response, model=model_name,
                                 n=int(len(dd)), r2=float(r2),
                                 coefficients_json=json.dumps(coefs),
                                 note="OLS diagnostic using species with precision_status=ok and current-mask core-summary covariates; aligned length is a genome-length proxy, NOT genetic map length; mass/clade are proxies; no primary-panel recombination map or independent demographic/mutation calibration available"))
    return pd.DataFrame(rows)


def _corrected_current_primary(g):
    """Current-PAF frame with ALL current core-mask covariates populated.

    plateau_joint.current_paf_primary replaces diversity but intentionally left
    legacy aligned/ratio_core/ts_core columns for backward compatibility with
    approved Stage 2-4 artifacts. Stage 1 v6 must not use those legacy values.
    """
    gc0 = s2.current_paf_primary(g)
    cur = pd.read_csv(ROOT / "results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv",
                      sep="\t")
    cur_cols = [c for c in cur.columns if c != "species"]
    gc = gc0.drop(columns=[c for c in cur_cols if c in gc0.columns]).merge(
        cur, on="species", how="left", validate="one_to_one")
    # Preserve current diversity definition while replacing every overlapping
    # genome-structure covariate with the current core-mask summary.
    pi_current = pd.to_numeric(gc["pi_core"], errors="coerce")
    assert np.allclose(pi_current.to_numpy(float), gc0["pi_total"].to_numpy(float),
                       equal_nan=True, atol=1e-12, rtol=0), "current summary pi_core mismatch"
    gc["pi_total"] = pi_current
    gc["pi_co"] = pi_current / (1.0 + pd.to_numeric(gc["ratio_core"], errors="coerce"))
    gc["pi_ch"] = gc["pi_total"] - gc["pi_co"]
    return gc, gc0, cur


def _phylogeny_input_and_run(g, gc):
    """Write corrected primary input and invoke the R PGLS/PIC helper."""
    import re
    tree = ROOT / "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
    tree_text = tree.read_text()
    # Tip labels (internal node labels in this Newick are numeric after ')').
    cleaned = re.sub(r"\)[0-9.]+:", "):", tree_text)
    tree_tips = set(re.findall(r"[,(]([A-Za-z0-9_.-]+):", cleaned))
    if not tree_tips:
        raise RuntimeError("could not parse phylogeny tip labels")

    def key_of(s):
        base = str(s).split("(")[0].strip().lower().replace(" ", "_")
        if base in tree_tips:
            return base
        pref = sorted(t for t in tree_tips if t.startswith(base + "_"))
        if len(pref) == 1:
            return pref[0]
        k2 = "_".join(base.split("_")[:2])
        if k2 in tree_tips:
            return k2
        pref2 = sorted(t for t in tree_tips if t.startswith(k2 + "_"))
        if len(pref2) == 1:
            return pref2[0]
        return base
    rows = []
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        for _, r in df.iterrows():
            mass = pd.to_numeric(pd.Series([r.get("mass_g", np.nan)]), errors="coerce").iloc[0]
            rows.append(dict(
                mask=mask, species=r["species"], key=key_of(r["species"]),
                logPi=float(np.log10(r["pi_total"])) if r["pi_total"] > 0 else np.nan,
                logNc=float(np.log10(r["nc"])) if r["nc"] > 0 else np.nan,
                logMass=float(np.log10(mass)) if pd.notna(mass) and mass > 0 else np.nan,
                clade=str(r.get("clade", "")),
                high=int(float(r["nc"]) >= 1e9), nc=float(r["nc"])))
    inp = OUT / "stage1_phylogeny_input.tsv"
    pd.DataFrame(rows).to_csv(inp, sep="\t", index=False)
    sens = OUT / "stage1_phylogeny_sensitivity.tsv"
    pic = OUT / "stage1_phylogeny_high_pic.tsv"
    contrasts = OUT / "stage1_phylogeny_high_contrasts.tsv"
    subprocess.run(
        ["Rscript", "--vanilla", str(ROOT / "analysis" / "plateau_effective_phylogeny.R"),
         str(inp), str(tree), str(sens), str(pic), str(contrasts)],
        check=True, cwd=str(ROOT))
    return inp, sens, pic


def _genealogical_sensitivity(hc: pd.DataFrame, measure: pd.DataFrame) -> pd.DataFrame:
    """Operational genomics/technical sensitivity using species-level variances.

    Technical reciprocal-direction/assembly variance is held fixed and only
    genomic within-direction HAC variance is inflated. For a general effective
    genealogical replication scale G>=1:
      Var_pred_s(G) = t_s + (b_s / G) * g_s,
    where g_s/t_s are species-specific genomic/technical log10 variances and
    b_s is species B_eff_min. Group break-even solves
      mean_s(t_s + (b_s/G) g_s) = observed_group_var.
    G is an unknown operational scale (recombination/demographic dependence is
    not estimated); no 1+C coalescent mapping or true genealogical claim is made.
    """
    phis = [1, 2, 5, 10, 20, 50, 100, 200]
    Gs = [1, 2, 3, 4, 5, 10, 20, 50, 100, 1000]
    rows = []
    for mask in ("legacy_primary", "current_paf_matched"):
        hcm = hc[hc["mask"] == mask].copy()
        for th in (1e9, 1e10):
            sub_h = hcm[hcm["nc"] >= th].copy()
            if len(sub_h) == 0:
                continue
            label = f"Nc>={th:g}"
            mrow = measure[(measure["mask"] == mask) &
                           (measure["group_type"] == "cumulative") &
                           (measure["label"] == label)]
            if len(mrow) == 0:
                continue
            m = mrow.iloc[0]
            obs_var = float(m["observed_log_var"])
            total_proxy = float(m["mean_measurement_var_partial"])
            within = float(m["mean_measurement_var_partial_within"])
            tech = max(0.0, total_proxy - within)
            tech_frac = tech / total_proxy if total_proxy > 0 else np.nan
            med_b = float(sub_h["b_eff_min"].median())
            # Species-level actual variances and effective counts.
            sub_h["g_s"] = pd.to_numeric(sub_h["log10_var_within"], errors="coerce").clip(lower=0)
            sub_h["t_s"] = (pd.to_numeric(sub_h["log10_var_total"], errors="coerce") -
                            sub_h["g_s"]).clip(lower=0)
            sub_h["b_s"] = pd.to_numeric(sub_h["b_eff_min"], errors="coerce")
            valid = sub_h["g_s"].notna() & sub_h["t_s"].notna() & sub_h["b_s"].notna()
            sub_h = sub_h[valid].copy()
            if len(sub_h) == 0:
                continue
            mean_g = float(sub_h["g_s"].mean())
            mean_t = float(sub_h["t_s"].mean())
            mean_bg = float((sub_h["b_s"] * sub_h["g_s"]).mean())
            denom = obs_var - mean_t
            phi_break = (denom / mean_g) if (denom > 0 and mean_g > 0) else np.nan
            G_break = (mean_bg / denom) if (denom > 0 and mean_bg > 0) else np.nan
            # Group phi scenarios (technical fixed; genomic inflated by phi).
            for phi in phis:
                inflated_gen = float(phi) * mean_g
                inflated_total = mean_t + inflated_gen
                raw_latent = obs_var - inflated_total
                feas = bool(raw_latent >= -1e-12)
                latent = float(max(0.0, raw_latent)) if feas else np.nan
                rows.append(dict(
                    row_type="group_phi_scenario", mask=mask, threshold=th,
                    species="", n_high=int(len(sub_h)), phi=float(phi),
                    G=np.nan, median_b_eff_min=med_b, b_eff_min=np.nan,
                    effective_genealogical_units=np.nan,
                    relative_se_inflation=float(np.sqrt(phi)),
                    observed_log_var=obs_var,
                    total_proxy_measurement_var=total_proxy,
                    genomic_proxy_var=mean_g, technical_proxy_var=mean_t,
                    technical_fraction=mean_t / total_proxy if total_proxy > 0 else np.nan,
                    inflated_genomic_var=inflated_gen,
                    inflated_total_var=inflated_total,
                    feasible_scenario=feas,
                    latent_var_after_proxy=latent,
                    latent_sd_after_proxy=(float(np.sqrt(latent)) if feas else np.nan),
                    phi_break_even=float(phi_break) if np.isfinite(phi_break) else np.nan,
                    g_break_even=float(G_break) if np.isfinite(G_break) else np.nan,
                    note="operational sensitivity bound only; technical variance fixed; not estimated true genealogical replication"))
            # Group species-level effective-units G scenarios.
            for G in Gs:
                pred_s = sub_h["t_s"] + (sub_h["b_s"] / float(G)) * sub_h["g_s"]
                pred_mean = float(pred_s.mean())
                raw_latent = obs_var - pred_mean
                feas = bool(raw_latent >= -1e-12)
                latent = float(max(0.0, raw_latent)) if feas else np.nan
                rows.append(dict(
                    row_type="group_effective_units_scenario", mask=mask,
                    threshold=th, species="", n_high=int(len(sub_h)),
                    phi=np.nan, G=float(G), median_b_eff_min=med_b,
                    b_eff_min=np.nan, effective_genealogical_units=float(G),
                    relative_se_inflation=np.nan,
                    observed_log_var=obs_var,
                    total_proxy_measurement_var=total_proxy,
                    genomic_proxy_var=mean_g, technical_proxy_var=mean_t,
                    technical_fraction=mean_t / total_proxy if total_proxy > 0 else np.nan,
                    inflated_genomic_var=float((sub_h["b_s"] * sub_h["g_s"]).mean() / G),
                    inflated_total_var=pred_mean,
                    feasible_scenario=feas,
                    latent_var_after_proxy=latent,
                    latent_sd_after_proxy=(float(np.sqrt(latent)) if feas else np.nan),
                    phi_break_even=float(phi_break) if np.isfinite(phi_break) else np.nan,
                    g_break_even=float(G_break) if np.isfinite(G_break) else np.nan,
                    note="species-level genomic/technical averaging with general effective genealogical units G; not estimated true genealogical replication"))
            # Per-species phi and G profiles using each species's own values.
            for _, sr in sub_h.iterrows():
                denom_s = obs_var - float(sr["t_s"])
                gbreak_s = (float(sr["b_s"]) * float(sr["g_s"]) / denom_s
                            if denom_s > 0 else np.nan)
                phi_break_s = (denom_s / float(sr["g_s"])
                               if denom_s > 0 and float(sr["g_s"]) > 0 else np.nan)
                for phi in phis:
                    phi_s = float(phi)
                    pred = float(sr["t_s"] + phi_s * sr["g_s"])
                    raw_latent = obs_var - pred
                    feas = bool(raw_latent >= -1e-12)
                    rows.append(dict(
                        row_type="high_species_phi_scenario", mask=mask,
                        threshold=th, species=sr["species"], n_high=len(sub_h),
                        phi=phi_s, G=np.nan, median_b_eff_min=med_b,
                        b_eff_min=float(sr["b_s"]),
                        effective_genealogical_units=(float(sr["b_s"]) / phi_s if phi_s > 0 else np.nan),
                        relative_se_inflation=float(np.sqrt(phi_s)),
                        observed_log_var=obs_var,
                        total_proxy_measurement_var=float(sr["g_s"] + sr["t_s"]),
                        genomic_proxy_var=float(sr["g_s"]),
                        technical_proxy_var=float(sr["t_s"]),
                        technical_fraction=(float(sr["t_s"]) / float(sr["g_s"] + sr["t_s"])
                                            if (sr["g_s"] + sr["t_s"]) > 0 else np.nan),
                        inflated_genomic_var=phi_s * float(sr["g_s"]),
                        inflated_total_var=pred,
                        feasible_scenario=feas,
                        latent_var_after_proxy=(float(max(0.0, raw_latent)) if feas else np.nan),
                        latent_sd_after_proxy=(float(np.sqrt(max(0.0, raw_latent))) if feas else np.nan),
                        phi_break_even=float(phi_break_s) if np.isfinite(phi_break_s) else np.nan,
                        group_phi_break_even=float(phi_break) if np.isfinite(phi_break) else np.nan,
                        g_break_even=float(gbreak_s) if np.isfinite(gbreak_s) else np.nan,
                        group_g_break_even=float(G_break) if np.isfinite(G_break) else np.nan,
                        note="species-specific genomic/technical variances; species-specific phi_break and G_break; operational bound only; not estimated true genealogical replication"))
                for G in Gs:
                    phi_s = float(sr["b_s"]) / float(G)
                    pred = float(sr["t_s"] + phi_s * sr["g_s"])
                    raw_latent = obs_var - pred
                    feas = bool(raw_latent >= -1e-12)
                    rows.append(dict(
                        row_type="high_species_effective_units_scenario", mask=mask,
                        threshold=th, species=sr["species"], n_high=len(sub_h),
                        phi=np.nan, G=float(G), median_b_eff_min=med_b,
                        b_eff_min=float(sr["b_s"]),
                        effective_genealogical_units=float(G),
                        relative_se_inflation=float(np.sqrt(phi_s)),
                        observed_log_var=obs_var,
                        total_proxy_measurement_var=float(sr["g_s"] + sr["t_s"]),
                        genomic_proxy_var=float(sr["g_s"]),
                        technical_proxy_var=float(sr["t_s"]),
                        technical_fraction=(float(sr["t_s"]) / float(sr["g_s"] + sr["t_s"])
                                            if (sr["g_s"] + sr["t_s"]) > 0 else np.nan),
                        inflated_genomic_var=phi_s * float(sr["g_s"]),
                        inflated_total_var=pred,
                        feasible_scenario=feas,
                        latent_var_after_proxy=(float(max(0.0, raw_latent)) if feas else np.nan),
                        latent_sd_after_proxy=(float(np.sqrt(max(0.0, raw_latent))) if feas else np.nan),
                        phi_break_even=float(phi_break_s) if np.isfinite(phi_break_s) else np.nan,
                        group_phi_break_even=float(phi_break) if np.isfinite(phi_break) else np.nan,
                        g_break_even=float(gbreak_s) if np.isfinite(gbreak_s) else np.nan,
                        group_g_break_even=float(G_break) if np.isfinite(G_break) else np.nan,
                        note="species-specific genomic/technical variances with species-specific phi_break and G_break and general effective genealogical units G; not estimated true genealogical replication"))
    return pd.DataFrame(rows)

def _compensation_bounds(g, gc) -> pd.DataFrame:
    """Operational genealogical-shortening and mutation-ancestry covariance bounds."""
    rows = []
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        high = df["nc"].to_numpy(float) >= 1e9
        low_all = ((df["nc"].to_numpy(float) >= 1e7) &
                   (df["nc"].to_numpy(float) < 1e9))
        high_clades = sorted(df.loc[high, "clade"].dropna().unique())
        high_groups = sorted(df.loc[high, "census_source_group"].dropna().unique())
        low_clade = low_all & df["clade"].isin(high_clades).to_numpy()
        low_source = low_all & df["census_source_group"].isin(high_groups).to_numpy()
        x = np.log10(df["nc"].to_numpy(float))
        y = np.log10(df["pi_total"].to_numpy(float))
        comps = [
            ("all_lower_all_clades", low_all, None),
            ("clade_matched_Birds_Fish", low_clade, None),
            ("clade_proportion_reweighted", low_clade, "clade_weight"),
            ("source_matched_high_groups", low_source, None),
        ]
        for comp, low, weighting in comps:
            if low.sum() < 3 or high.sum() < 2:
                continue
            X = np.column_stack([np.ones(int(low.sum())), x[low]])
            if weighting == "clade_weight":
                hp = df.loc[high, "clade"].value_counts(normalize=True)
                lc = df.loc[low, "clade"].value_counts()
                w = np.array([hp.get(cl, 0.0) / lc.get(cl, 1.0)
                              for cl in df.loc[low, "clade"]], float)
                if w.sum() <= 0:
                    continue
                w = w / w.sum()
                sw = np.sqrt(w)
                b = np.linalg.lstsq(X * sw[:, None], y[low] * sw, rcond=None)[0]
                low_res = y[low] - X @ b
                low_sd = float(np.sqrt(np.sum(w * low_res ** 2) /
                                       max(1e-300, 1.0 - np.sum(w ** 2))))
            else:
                b = np.linalg.lstsq(X, y[low], rcond=None)[0]
                low_res = y[low] - X @ b
                low_sd = float(np.std(low_res, ddof=1))
            hi_res = y[high] - (b[0] + b[1] * x[high])
            obs_sd = float(np.std(hi_res, ddof=1))
            mean_res = float(np.mean(hi_res))
            low_var, obs_var = low_sd ** 2, obs_sd ** 2
            var_ratio = obs_var / low_var if low_var > 0 else np.nan
            mean_mult = float(10.0 ** mean_res)
            min_mu = max(0.0, low_sd - obs_sd)
            base = dict(
                mask=mask, comparator=comp, n_low=int(low.sum()), n_high=int(high.sum()),
                lower_resid_sd=low_sd, high_resid_sd=obs_sd,
                observed_high_resid_mean=mean_res,
                mean_multiplicative_shift_vs_lower_trend=mean_mult,
                required_mean_log10_shortening=float(-mean_res),
                variance_ratio_high_low=var_ratio,
                var_reduction_fraction=float(1.0 - var_ratio) if np.isfinite(var_ratio) else np.nan,
                pure_genealogy_required_T_sd=obs_sd,
                pure_genealogy_T_sd_fraction=float(obs_sd / low_sd) if low_sd > 0 else np.nan,
                min_mu_sd_perfect_negative_covariance=min_mu,
                sigma_T=np.nan, sigma_mu=np.nan,
                cov_required=np.nan, rho_required=np.nan, feasible=np.nan,
                scenario_type="summary",
                note="operational model-relative bound; not independent demographic/mutation calibration or biological evidence")
            rows.append(base)
            for mu in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30):
                cov_req = (obs_var - low_var - mu * mu) / 2.0
                rho_req = (cov_req / (low_sd * mu)) if low_sd > 0 and mu > 0 else np.nan
                row = dict(base)
                row.update(scenario_type="mutation_ancestry_covariance",
                           sigma_T=low_sd, sigma_mu=mu,
                           cov_required=float(cov_req), rho_required=float(rho_req),
                           feasible=bool(abs(rho_req) <= 1.0) if np.isfinite(rho_req) else False,
                           note="T residual SD fixed at lower comparator; negative covariance required; model-relative bound, not independent calibration")
                rows.append(row)
            for tf in (0.5, 0.75, 0.9, 1.0):
                for mf in (0.05, 0.10, 0.20, 0.30):
                    st = tf * low_sd
                    sm = mf * low_sd
                    cov_req = (obs_var - st * st - sm * sm) / 2.0
                    rho_req = cov_req / (st * sm) if st > 0 and sm > 0 else np.nan
                    row = dict(base)
                    row.update(scenario_type="combined",
                               sigma_T=float(st), sigma_mu=float(sm),
                               cov_required=float(cov_req), rho_required=float(rho_req),
                               feasible=bool(abs(rho_req) <= 1.0) if np.isfinite(rho_req) else False,
                               note="combined genealogical-shortening and mutation-ancestry covariance scenario; model-relative bound")
                    rows.append(row)
    return pd.DataFrame(rows)

def _compression_persistence_criterion(p_reweighted, p_source, interval_coverage,
                                           negative_fraction, alpha=0.05,
                                           min_coverage=0.50):
    """Correctly oriented lower-tail persistence criterion (smaller p = stronger compression)."""
    pr = [float(x) for x in p_reweighted]
    ps = [float(x) for x in p_source]
    cov = [float(x) for x in interval_coverage]
    nf = [float(x) for x in negative_fraction]
    return bool(len(pr) > 0 and len(ps) > 0 and len(cov) > 0 and len(nf) > 0 and
                all(np.isfinite(x) and x <= alpha for x in pr) and
                all(np.isfinite(x) and x <= alpha for x in ps) and
                all(np.isfinite(x) and x >= min_coverage for x in cov) and
                all(np.isfinite(x) and x < 1.0 for x in nf))


def _individual_replication_criterion(individual_ids_by_species,
                                      min_required=2):
    """Require >=min_required distinct biological individual IDs for EVERY species."""
    if not isinstance(individual_ids_by_species, dict) or len(individual_ids_by_species) == 0:
        return False
    for ids in individual_ids_by_species.values():
        try:
            if len(set(ids)) < int(min_required):
                return False
        except Exception:
            return False
    return True


def _tracked_repo_files():
    try:
        out = subprocess.check_output(["git", "ls-files"], cwd=str(ROOT), text=True)
        return set(out.splitlines())
    except Exception:
        return set()


def _load_validated_tracked_table(tracked, candidates, required_columns):
    """Find and parse a tracked tabular file with required columns; filename alone never suffices."""
    for rel in candidates:
        if rel not in tracked:
            continue
        path = ROOT / rel
        if not path.exists() or path.suffix.lower() not in (".tsv", ".csv", ".txt"):
            continue
        try:
            sep = "," if path.suffix.lower() == ".csv" else "\t"
            df = pd.read_csv(path, sep=sep)
        except Exception:
            continue
        if not set(required_columns).issubset(set(df.columns)):
            continue
        if len(df) == 0:
            continue
        return df, rel
    return None, None


ALLOWED_SOURCE_TYPES = {"pedigree", "mutation_accumulation", "life_table", "mark_recapture",
                        "external_demographic_model", "independent_experiment",
                        "independent_survey", "published_estimate"}

def _independent_label_valid(text):
    t = str(text).strip().lower()
    return t in {"pedigree", "mutation_accumulation", "life_table", "mark_recapture",
                 "external_demographic_model", "independent_experiment",
                 "independent_survey", "published_estimate"}


def _provenance_valid(df):
    """Structured provenance: allowlisted type, concise DOI/URL/PMID/accession reference, true independence."""
    import re
    if df is None or len(df) == 0:
        return False, 0
    bad = 0
    for _, r in df.iterrows():
        st = str(r.get("source_type", "")).strip().lower()
        ref = str(r.get("source_reference", "")).strip()
        flag = str(r.get("independent_of_diversity", "")).strip().lower() in ("true", "1", "yes")
        ref_ok = bool(re.search(
            r"^(10\.[0-9]{4,9}/[A-Za-z0-9][A-Za-z0-9._/-]{3,}|https?://[A-Za-z0-9.-]+\.[A-Za-z]{2,}/\S+|"
            r"doi:10\.[0-9]{4,9}/[A-Za-z0-9][A-Za-z0-9._/-]{3,}|PMID:[1-9][0-9]{4,}|"
            r"accession[: ](?=[A-Za-z0-9_.-]*[0-9])[A-Za-z0-9_.-]{4,})$",
            ref, re.I))
        formula_bad = bool(re.search(r"(pi_total|4\s*\*\s*mu|4\s*mu|circular|diversity|heterozygosity|observed_pi|psmc_from_pi|[πμ=();])", ref, re.I))
        if re.match(r"^accession[: ](unknown|none|na|n/a)$", ref, re.I):
            ref_ok = False
        if re.match(r"^PMID:0+$", ref, re.I):
            ref_ok = False
        if not (st in ALLOWED_SOURCE_TYPES and ref_ok and flag and not formula_bad):
            bad += 1
    return bad == 0, bad

def _load_independence_registry():
    path = OUT / "stage1_independence_registry.tsv"
    if not path.exists():
        return pd.DataFrame(columns=["lineage_id", "source_type", "source_reference", "inputs_excluded"])
    try:
        return pd.read_csv(path, sep="\t")
    except Exception:
        return pd.DataFrame(columns=["lineage_id", "source_type", "source_reference", "inputs_excluded"])


def _canonical_calibration(df, value_cols, include_cols=()):
    """Canonical observation frame used for BOTH lineage hashing and metric scoring."""
    base = ["species", "lineage_id", "source_type", "source_reference"] + list(value_cols) + list(include_cols)
    if df is None or any(c not in df.columns for c in base):
        return pd.DataFrame()
    d = df[base].copy()
    for c in ["species", "lineage_id", "source_reference"] + list(include_cols):
        if c in d.columns and d[c].dtype == object:
            d[c] = d[c].astype(str).str.strip()
    if "source_type" in d.columns:
        d["source_type"] = d["source_type"].astype(str).str.strip().str.lower()
    if "independent_of_diversity" in d.columns:
        b = d["independent_of_diversity"].astype(str).str.strip().str.lower()
        d["independent_of_diversity"] = np.where(b.isin(["true", "1", "yes"]), "true",
                                                 np.where(b.isin(["false", "0", "no"]), "false", b))
    if "independent_source" in d.columns:
        d["independent_source"] = d["independent_source"].astype(str).str.strip().str.lower()
    if "Ne_source" in d.columns:
        d["Ne_source"] = d["Ne_source"].astype(str).str.strip().str.lower()
    for c in value_cols:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna(subset=list(value_cols))
    # Drop columns that are not authenticated from canonical hash? Keep include cols hashed too.
    return d.sort_values(base).reset_index(drop=True)


def _lineage_estimate_hash(df, value_cols, include_cols=()):
    cols = ["species", "lineage_id", "source_type", "source_reference"] + list(value_cols) + list(include_cols)
    if df is None or any(c not in df.columns for c in cols):
        return None
    use = df[cols].sort_values("species").fillna("")
    return hashlib.sha256(use.to_csv(index=False).encode()).hexdigest()


def _lineage_valid(df, value_cols, registry=None, include_cols=()):
    """Bind calibration values and all dedup/scoring metadata to audited tracked lineage hashes."""
    if df is None or len(df) == 0 or "lineage_id" not in df.columns:
        return False
    registry = _load_independence_registry()
    if registry is None or len(registry) == 0:
        return False
    required_excl = {"pi_total", "pi_ch", "pi_co"}
    tracked = _tracked_repo_files()
    # Canonicalize input hash view identically to evaluator scoring frame.
    canon = _canonical_calibration(df, value_cols, include_cols)
    if len(canon) == 0:
        return False
    estimate_sha = _lineage_estimate_hash(canon, value_cols, include_cols)
    if estimate_sha is None:
        return False
    df = canon
    for _, r in df.iterrows():
        lid = str(r.get("lineage_id", "")).strip()
        st = str(r.get("source_type", "")).strip().lower()
        ref = str(r.get("source_reference", "")).strip()
        m = registry[registry["lineage_id"].astype(str).str.strip() == lid]
        if len(m) == 0:
            return False
        ok = False
        for _, rr in m.iterrows():
            excl = {x.strip() for x in str(rr.get("inputs_excluded", "")).split(",")}
            art = str(rr.get("artifact_path", "")).strip()
            asha = str(rr.get("artifact_sha256", "")).strip().lower()
            esha = str(rr.get("estimate_sha256", "")).strip().lower()
            art_ok = False
            if art in tracked and (ROOT / art).exists():
                art_ok = hashlib.sha256((ROOT / art).read_bytes()).hexdigest() == asha
            if (str(rr.get("source_type", "")).strip().lower() == st and
                str(rr.get("source_reference", "")).strip() == ref and
                (required_excl.issubset(excl) or "all_diversity_responses" in excl) and
                art_ok and esha == estimate_sha):
                ok = True; break
        if not ok:
            return False
    return True


def _is_affine_circular(y, x):
    if len(x) < 3 or np.std(x) <= 0 or not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        return False
    b1, b0 = np.polyfit(x, y, 1)
    pred = b0 + b1 * x
    ss_res = float(np.sum((y - pred) ** 2)); ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    max_res = float(np.max(np.abs(y - pred)))
    return bool(b1 > 0 and (r2 > 1.0 - 1e-12 or (r2 > 0.999999 and max_res <= 1.0)))


def _individual_variance_sensitivity(measure):
    rows = []
    sigmas = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40]
    for mask in ("legacy_primary", "current_paf_matched"):
        for th in (1e9, 1e10):
            m = measure[(measure["mask"] == mask) & (measure["group_type"] == "cumulative") &
                        (measure["label"] == f"Nc>={th:g}")]
            if len(m) == 0: continue
            m = m.iloc[0]
            obs = float(m["observed_log_var"])
            proxy = float(m["mean_measurement_var_partial"])
            max_ind_sd = float(np.sqrt(max(0.0, obs - proxy)))
            for sig in sigmas:
                raw_latent = obs - proxy - sig * sig
                feasible = bool(raw_latent >= -1e-12)
                latent = float(max(0.0, raw_latent)) if feasible else np.nan
                rows.append(dict(mask=mask, census_threshold=th, observed_log_var=obs,
                                 measurement_proxy_var=proxy, sigma_individual_log10=sig,
                                 individual_var_fraction=(sig * sig / obs if obs > 0 else np.nan),
                                 feasible_scenario=feasible,
                                 latent_species_var=latent,
                                 latent_species_sd=(float(np.sqrt(latent)) if feasible else np.nan),
                                 max_sigma_individual_allowed=max_ind_sd,
                                 note="individual deviation is unidentified; infeasible if proxy+individual variance exceeds observed; sensitivity model only, not an estimate"))
    return pd.DataFrame(rows)


def _upper_edge_calibration_available(null_max, null_min, null_range):
    try:
        return bool(np.isfinite(null_max) and np.isfinite(null_min) and
                    np.isfinite(null_range) and null_max > 0 and null_min > 0 and null_range > 0)
    except Exception:
        return False


def _upper_edge_sensitivity(primary):
    """Calibrated scalar upper-edge/lower-tail statistic with independent validation and power."""
    B = 200000
    valB = 200000
    null_seed = 42
    val_seed = 20261226
    scales = (0.5, 0.25, 0.1)
    rows = []
    power_rows = []
    val_flags = {}
    low_maps = {}
    for mask, df in primary.items():
        lw = df[(df["nc"].to_numpy(float) >= 1e7) & (df["nc"].to_numpy(float) < 1e9)].sort_values("species")
        low_maps[mask] = dict(zip(lw["species"].astype(str), lw["pi_total"].to_numpy(float)))
    common_lower = sorted(set.intersection(*(set(v.keys()) for v in low_maps.values()))) if low_maps else []
    n_high_ref = max((int((df["nc"].to_numpy(float) >= 1e9).sum()) for df in primary.values()), default=0)
    val_idx_shared = np.random.default_rng(val_seed).integers(0, len(common_lower), (valB, n_high_ref)) if common_lower and n_high_ref else None
    for mask, df in primary.items():
        h = df[df["nc"].to_numpy(float) >= 1e9]
        low = df[(df["nc"].to_numpy(float) >= 1e7) & (df["nc"].to_numpy(float) < 1e9)]
        if len(h) == 0 or len(low) == 0: continue
        hp = h["pi_total"].to_numpy(float); lp = low["pi_total"].to_numpy(float)
        shift = float(hp.mean() - lp.mean())
        null_max = float(lp.max() + shift); null_min = float(lp.min() + shift)
        obs_max = float(hp.max()); obs_min = float(hp.min())
        null_range = null_max - null_min; obs_range = obs_max - obs_min
        cal_valid = _upper_edge_calibration_available(null_max, null_min, null_range)
        if not cal_valid:
            rows.append(dict(mask=mask, high_n=len(h), lower_n=len(low),
                             high_mean=float(hp.mean()), lower_mean=float(lp.mean()),
                             additive_shift=shift, high_max=obs_max, high_min=obs_min,
                             null_max=null_max, null_min=null_min,
                             upper_edge_shortfall=np.nan, lower_tail_elevation=np.nan,
                             range_ratio=np.nan, raw_threshold_met=False,
                             calibrated_statistic_T=np.nan, calibrated_null_T_q95=np.nan,
                             calibrated_p_value=np.nan, matched_null_B=B,
                             matched_null_seed=null_seed, matched_null_criterion_rate=np.nan,
                             matched_null_both_tail_rate=np.nan, validation_seed=val_seed,
                             validation_B=valB, validation_false_support_rate=np.nan,
                             validation_power_scale_0_5=np.nan, validation_power_scale_0_25=np.nan,
                             validation_power_scale_0_1=np.nan,
                             perfect_concentration_supported=False,
                             calibration_valid=False,
                             calibration_status="unavailable: nonpositive or nonfinite shifted null",
                             calibrated_upper_edge_supported=False, passes_criterion=False,
                             threshold_text="unavailable undefined upper-edge calibration"))
            power_rows.append(dict(mask=mask, scenario="unavailable_upper_edge_calibration",
                                   n_sim=0, support_rate=np.nan, threshold_T=np.nan, seed=val_seed))
            val_flags[mask] = np.zeros(valB, dtype=bool)
            continue
        shortfall = 1.0 - obs_max / null_max if null_max > 0 else np.nan
        elevation = obs_min / null_min - 1.0 if null_min > 0 else np.nan
        range_ratio = obs_range / null_range if null_range > 0 else np.nan
        raw_met = bool(shortfall >= 0.05 and elevation >= 0.05 and range_ratio <= 0.95)
        T_obs = float(min(shortfall, elevation))
        # Null distribution of scalar T = min(shortfall,elevation) (B=200000, seed42).
        rng = np.random.default_rng(null_seed)
        samp = lp[rng.integers(0, len(lp), (B, len(hp)))]
        smean = samp.mean(axis=1)
        smax = samp.max(axis=1) + hp.mean() - smean
        smin = samp.min(axis=1) + hp.mean() - smean
        s_short = (1.0 - smax / null_max) if null_max > 0 else np.full(B, np.nan)
        s_elev = (smin / null_min - 1.0) if null_min > 0 else np.full(B, np.nan)
        T_null = np.minimum(s_short, s_elev)
        q95 = float(np.nanquantile(T_null, 0.95))
        p_value = float((1.0 + np.sum(T_null >= T_obs)) / (B + 1.0))
        supported = bool(p_value <= 0.05 and range_ratio <= 0.95)
        # Diagnostic old rates retained for comparison.
        null_criterion_rate = float(np.mean((s_short >= 0.05) & (s_elev >= 0.05) &
                                           ((smax - smin) / null_range <= 0.95)))
        null_both_rate = float(np.mean((s_short >= shortfall) & (s_elev >= elevation)))
        # Independent validation: false support under null (seed 20261226).
        # Species-paired validation across masks: shared lower species/order and shared resample indices.
        lp_paired = np.array([low_maps[mask][sp] for sp in common_lower], float)
        idx = val_idx_shared[:, :len(hp)]
        sv = lp_paired[idx]
        smeanv = sv.mean(axis=1)
        smaxv = sv.max(axis=1) + hp.mean() - smeanv
        sminv = sv.min(axis=1) + hp.mean() - smeanv
        T_val = np.minimum(1.0 - smaxv / null_max, sminv / null_min - 1.0)
        range_val = (smaxv - sminv) / null_range
        val_support = (T_val >= q95) & (range_val <= 0.95)
        false_rate = float(np.mean(val_support))
        val_flags[mask] = val_support
        # Power under perfect concentration.
        T_perfect = float(min(1.0 - float(hp.mean()) / null_max,
                              float(hp.mean()) / null_min - 1.0))
        perfect_supported = bool(T_perfect >= q95 and 0.0 <= 0.95)
        power_rows.append(dict(mask=mask, scenario="perfect_concentration", n_sim=valB,
                               support_rate=float(perfect_supported), threshold_T=q95,
                               seed=val_seed))
        power_rows.append(dict(mask=mask, scenario="independent_null_validation", n_sim=valB,
                               support_rate=false_rate, threshold_T=q95, seed=val_seed))
        power_vals = {}
        for sc in scales:
            rngp = np.random.default_rng(val_seed + int(sc * 1000))
            svn = lp[rngp.integers(0, len(lp), (valB, len(hp)))]
            y = hp.mean() + sc * (svn - svn.mean(axis=1, keepdims=True))
            ymax = y.max(axis=1); ymin = y.min(axis=1)
            Tp = np.minimum(1.0 - ymax / null_max, ymin / null_min - 1.0)
            rp = (ymax - ymin) / null_range
            pw = float(np.mean((Tp >= q95) & (rp <= 0.95)))
            power_vals[sc] = pw
            power_rows.append(dict(mask=mask, scenario=f"nondegenerate_scale_{sc}", n_sim=valB,
                                   support_rate=pw, threshold_T=q95, seed=int(val_seed + int(sc * 1000))))
        rows.append(dict(mask=mask, high_n=len(h), lower_n=len(low),
                         high_mean=float(hp.mean()), lower_mean=float(lp.mean()),
                         additive_shift=shift, high_max=obs_max, high_min=obs_min,
                         null_max=null_max, null_min=null_min,
                         upper_edge_shortfall=float(shortfall),
                         lower_tail_elevation=float(elevation),
                         range_ratio=float(range_ratio),
                         raw_threshold_met=raw_met,
                         calibrated_statistic_T=T_obs,
                         calibrated_null_T_q95=q95,
                         calibrated_p_value=p_value,
                         matched_null_B=B, matched_null_seed=null_seed,
                         matched_null_criterion_rate=null_criterion_rate,
                         matched_null_both_tail_rate=null_both_rate,
                         validation_seed=val_seed, validation_B=valB,
                         validation_false_support_rate=false_rate,
                         validation_power_scale_0_5=power_vals[0.5],
                         validation_power_scale_0_25=power_vals[0.25],
                         validation_power_scale_0_1=power_vals[0.1],
                         perfect_concentration_supported=perfect_supported,
                         calibration_valid=True,
                         calibration_status="available",
                         calibrated_upper_edge_supported=supported,
                         passes_criterion=supported,
                         threshold_text="T=min(shortfall,elevation) empirical p<=0.05 (B=200000 seed42) and range_ratio<=0.95; validated false-support seed20261226 and power scenarios recorded"))
    out = pd.DataFrame(rows)
    if len(out) == 2:
        sim = float(np.mean(val_flags["legacy_primary"] & val_flags["current_paf_matched"]))
        out["validation_simultaneous_false_support_rate"] = sim
    else:
        out["validation_simultaneous_false_support_rate"] = np.nan
    return out, pd.DataFrame(power_rows)



def _null_bootstrap_valid(null):
    cols = {"residual_bootstrap_trend", "var_ratio_residual_ci_low_trend_fixed",
            "var_ratio_residual_ci_high_trend_fixed", "var_ratio_residual_ci_low",
            "var_ratio_residual_ci_high", "var_ratio_raw_ci_low", "var_ratio_raw_ci_high",
            "var_ratio_raw", "var_ratio_residual"}
    if null is None or not cols.issubset(set(null.columns)) or len(null) == 0:
        return False
    if set(null["residual_bootstrap_trend"]) != {"lower_census_trend_refit_each_resample"}:
        return False
    ci_cols = ["var_ratio_residual_ci_low", "var_ratio_residual_ci_high",
               "var_ratio_residual_ci_low_trend_fixed",
               "var_ratio_residual_ci_high_trend_fixed",
               "var_ratio_raw_ci_low", "var_ratio_raw_ci_high",
               "var_ratio_raw", "var_ratio_residual"]
    vals = null[ci_cols].to_numpy(float)
    if not np.isfinite(vals).all():
        return False
    for lo, hi in [("var_ratio_residual_ci_low", "var_ratio_residual_ci_high"),
                   ("var_ratio_residual_ci_low_trend_fixed", "var_ratio_residual_ci_high_trend_fixed"),
                   ("var_ratio_raw_ci_low", "var_ratio_raw_ci_high")]:
        if not (null[lo] <= null[hi]).all():
            return False
    if not (null[["var_ratio_raw", "var_ratio_residual"]] > 0).all().all():
        return False
    if not (vals > 0).all():
        return False
    return True


def _manifest_matches(existing, discovered):
    a = existing[["mask", "file_name"]].sort_values(["mask", "file_name"]).reset_index(drop=True)
    b = discovered[["mask", "file_name"]].sort_values(["mask", "file_name"]).reset_index(drop=True)
    return bool(a.equals(b))


def _missing_required_windows(manifest, window_dirs):
    missing = {}
    for mask, names in manifest.groupby("mask")["file_name"]:
        base = window_dirs.get(str(mask))
        if base is None:
            missing[str(mask)] = list(names)
            continue
        miss = sorted(str(n) for n in names if not (Path(base) / str(n)).exists())
        if miss:
            missing[str(mask)] = miss
    return missing


def _block_deletion_cohorts(primary, directions):
    rows = []
    dirs = directions[directions["spatial_status"] == "ok"].copy()
    for mask in ("legacy_primary", "current_paf_matched"):
        for th in (1e9, 1e10):
            df = primary[mask]
            species_set = set(df.loc[df["nc"].to_numpy(float) >= th, "species"])
            sub = dirs[(dirs["mask"] == mask) & (dirs["species"].isin(species_set))]
            recs = []
            for _, dr in sub.iterrows():
                raw = _read_win(Path(dr["window_file"])).copy()
                core = _classify_core(raw).copy()
                raw["blk"] = np.floor(raw["start"].to_numpy(float) / 1e7).astype(np.int64)
                core["blk"] = np.floor(core["start"].to_numpy(float) / 1e7).astype(np.int64)
                p0 = float(core["mm"].sum() / core["aligned"].sum())
                blocks = sorted(set(zip(core["seq"].astype(str), core["blk"].astype(int))))
                mx = 0.0
                for seq, blk in blocks:
                    c = core[~((core["seq"].astype(str) == seq) & (core["blk"] == blk))]
                    if len(c) == 0 or c["aligned"].sum() <= 0:
                        continue
                    p = float(c["mm"].sum() / c["aligned"].sum())
                    if p0 > 0:
                        mx = max(mx, abs(p - p0) / p0)
                recs.append((str(dr["species"]), float(mx)))
            if recs:
                mx_sp, mx = max(recs, key=lambda x: x[1])
                rows.append(dict(mask=mask, census_threshold=th, n_species=len(species_set),
                                 n_directions=len(recs),
                                 max_relative_block_deletion=float(mx),
                                 max_species=mx_sp,
                                 note="fixed-mask single 10Mb core-block deletion maximum relative change; direction files with spatial support only"))
    return pd.DataFrame(rows)


def _census_proxy_neutral_null(primary):
    """Census-proxy neutral null: Ne=Nc, published deduplicated mutation calibration.

    Primary prediction is the symmetric four-nucleotide equilibrium
    pi = theta/(1+4*theta/3), theta=4*Nc*mu. The infinite-alleles
    theta/(1+theta) result is retained only as a labelled diagnostic.
    Required mutation is the inversion mu_req=pi/(4*Nc*(1-4*pi/3)).
    """
    cal = pd.read_csv(OUT / "stage1_neutral_calibration.tsv", sep="\t")
    registry = _load_independence_registry()
    if not _lineage_valid(cal, ["value"], registry,
                          ["parameter", "clade", "species_sd_log10"]):
        raise ValueError("mutation calibration lineage validation failed")
    mut = cal[cal["parameter"] == "mutation_per_generation"].copy()
    mu_by_clade = {str(r["clade"]): float(r["value"]) for _, r in mut.iterrows()}
    if not mu_by_clade:
        raise ValueError("no mutation calibration")
    intervals_path = ROOT / "analysis" / "plateau_target" / "census_intervals.tsv"
    intervals = pd.read_csv(intervals_path, sep="\t") if intervals_path.exists() else pd.DataFrame()
    ip = {}
    if len(intervals):
        for _, ir in intervals.iterrows():
            ip[str(ir["species"]).strip()] = (float(ir.get("low", np.nan)),
                                              float(ir.get("high", np.nan)))
    rows = []
    for mask, df in primary.items():
        for _, r in df.iterrows():
            nc = float(r["nc"]); sp = str(r["species"]); clade = str(r.get("clade", ""))
            pi = float(r["pi_total"])
            mu = float(mu_by_clade.get(clade, np.nan))
            avail = bool(np.isfinite(mu) and mu > 0)
            low, high = ip.get(sp, (np.nan, np.nan))
            ok = bool(np.isfinite(pi) and 0 < pi < 0.75 and np.isfinite(nc) and nc > 0 and avail)
            if ok:
                theta = 4.0 * nc * mu
                pred_four = theta / (1.0 + (4.0 / 3.0) * theta)
                pred_inf = theta / (1.0 + theta)
                pred_low = theta
                theta_req = pi / (1.0 - (4.0 / 3.0) * pi)
                mu_req_four = theta_req / (4.0 * nc)
                mu_req_low = pi / (4.0 * nc)
                ne_req = theta_req / (4.0 * mu)
                ne_over_nc = ne_req / nc
                overest = (1.0 / ne_over_nc) if ne_over_nc > 0 else np.nan
                mu_iv_low = theta_req / (4.0 * low) if (np.isfinite(low) and low > 0) else np.nan
                mu_iv_high = theta_req / (4.0 * high) if (np.isfinite(high) and high > 0) else np.nan
            else:
                theta = pred_four = pred_inf = pred_low = theta_req = np.nan
                mu_req_four = mu_req_low = ne_req = ne_over_nc = overest = np.nan
                mu_iv_low = mu_iv_high = np.nan
            rows.append(dict(
                mask=mask, species=sp, clade=clade,
                census_nc=nc, pi_total=pi, mutation_calibration_available=avail,
                clade_mutation_rate=mu,
                theta_census=theta,
                predicted_pi_four_allele=pred_four,
                predicted_pi_infinite_alleles=pred_inf,
                predicted_pi_low_diversity=pred_low,
                observed_over_predicted_four_allele=(pi / pred_four) if (np.isfinite(pred_four) and pred_four > 0) else np.nan,
                observed_over_predicted_low_diversity=(pi / pred_low) if (np.isfinite(pred_low) and pred_low > 0) else np.nan,
                required_theta_four_allele=theta_req,
                required_mu_four_allele=mu_req_four,
                required_mu_low_diversity=mu_req_low,
                required_ne_four_allele=ne_req,
                required_ne_over_nc=ne_over_nc,
                implied_nc_overestimate_factor=overest,
                published_to_required_mu_ratio=(mu / mu_req_four) if (np.isfinite(mu_req_four) and mu_req_four > 0) else np.nan,
                required_mu_log10=np.log10(mu_req_four) if (np.isfinite(mu_req_four) and mu_req_four > 0) else np.nan,
                log10_census_nc=np.log10(nc) if (np.isfinite(nc) and nc > 0) else np.nan,
                high_1e7=bool(nc >= 1e7), high_1e9=bool(nc >= 1e9), high_1e10=bool(nc >= 1e10),
                census_interval_low=low, census_interval_high=high,
                has_census_interval=bool(np.isfinite(low) and np.isfinite(high)),
                required_mu_at_interval_low_census=mu_iv_low,
                required_mu_at_interval_high_census=mu_iv_high,
                note="census-proxy null (Ne=Nc); symmetric four-nucleotide theta/(1+4*theta/3) primary; published deduplicated mutation calibration; no fitted Ne"))
    obs = pd.DataFrame(rows)
    srows = []
    for mask in ("legacy_primary", "current_paf_matched"):
        for grp, cond in [
            ("all_calibrated", obs["mutation_calibration_available"]),
            ("high_Nc_ge_1e7", obs["high_1e7"]),
            ("high_Nc_ge_1e9", obs["high_1e9"]),
            ("high_Nc_ge_1e10", obs["high_1e10"]),
        ]:
            sub = obs[(obs["mask"] == mask) & cond & obs["mutation_calibration_available"] &
                      np.isfinite(obs["required_mu_four_allele"])]
            n = len(sub)
            if n:
                slope = (float(np.polyfit(sub["log10_census_nc"], sub["required_mu_log10"], 1)[0])
                         if n >= 3 and np.std(sub["log10_census_nc"]) > 0 else np.nan)
                rng = sub["required_mu_four_allele"].max() / sub["required_mu_four_allele"].min() if sub["required_mu_four_allele"].min() > 0 else np.nan
                iv = sub[sub["has_census_interval"]]
                ivf = (iv["required_mu_at_interval_low_census"] / iv["required_mu_at_interval_high_census"]).median() if len(iv) else np.nan
                pred_sd = float(np.std(np.log10(sub["predicted_pi_four_allele"]), ddof=1)) if n >= 2 else np.nan
            else:
                slope = rng = ivf = pred_sd = np.nan
            srows.append(dict(
                mask=mask, group=grp, n=n,
                observed_pi_median=float(sub["pi_total"].median()) if n else np.nan,
                observed_pi_log10_sd=float(np.std(np.log10(sub["pi_total"]), ddof=1)) if n >= 2 else np.nan,
                predicted_pi_four_median=float(sub["predicted_pi_four_allele"].median()) if n else np.nan,
                predicted_pi_four_log10_sd=pred_sd,
                predicted_pi_infinite_median=float(sub["predicted_pi_infinite_alleles"].median()) if n else np.nan,
                predicted_pi_low_median=float(sub["predicted_pi_low_diversity"].median()) if n else np.nan,
                required_mu_four_median=float(sub["required_mu_four_allele"].median()) if n else np.nan,
                required_mu_four_min=float(sub["required_mu_four_allele"].min()) if n else np.nan,
                required_mu_four_max=float(sub["required_mu_four_allele"].max()) if n else np.nan,
                published_mu_median=float(sub["clade_mutation_rate"].median()) if n else np.nan,
                published_to_required_mu_ratio_median=float(sub["published_to_required_mu_ratio"].median()) if n else np.nan,
                published_to_required_mu_ratio_min=float(sub["published_to_required_mu_ratio"].min()) if n else np.nan,
                required_mu_below_published_fraction=float((sub["required_mu_four_allele"] < sub["clade_mutation_rate"]).mean()) if n else np.nan,
                required_mu_log10_slope_vs_log10_nc=slope,
                required_mu_decline_factor_max_min=float(rng),
                required_ne_over_nc_median=float(sub["required_ne_over_nc"].median()) if n else np.nan,
                implied_nc_overestimate_factor_median=float(sub["implied_nc_overestimate_factor"].median()) if n else np.nan,
                n_with_census_interval=int(sub["has_census_interval"].sum()),
                interval_required_mu_factor_median=float(ivf),
                note="census-proxy null; symmetric four-nucleotide prediction; level and concentration kept separate; no fitted Ne"))
    return obs, pd.DataFrame(srows)


def _forecast_evidence(primary_frames):
    pred_path = ROOT / "analysis" / "plateau_stage4" / "stage4_predictions.tsv"
    pr = pd.read_csv(pred_path, sep="\t")
    rows = []
    for holdout in ("nc_ge_1e7", "nc_ge_1e6"):
        for mask, df in primary_frames.items():
            for threshold in (1e9, 1e10):
                sub = df[df["nc"].to_numpy(float) >= threshold]
                for comp, q in (("pi_total", 0.5), ("pi_co", 0.95)):
                    p = pr[(pr["mask"] == mask) & (pr["split"] == "census_holdout") &
                           (pr["heldout_group"] == holdout) &
                           (pr["model"] == "continuing_growth") &
                           (pr["component"] == comp) &
                           (pr["quantile"] == q)][["species", "prediction"]]
                    if comp not in sub.columns:
                        continue
                    m = sub[["species", comp]].merge(p, on="species", how="inner")
                    n = len(m)
                    exc = int((m[comp].to_numpy(float) > m["prediction"].to_numpy(float)).sum()) if n else 0
                    rows.append(dict(holdout_group=holdout, mask=mask, census_threshold=threshold,
                                     component=comp, quantile=q, n_high=n, n_exceed=exc,
                                     fraction_exceed=(exc / n if n else np.nan),
                                     qualification="exploratory Stage4 continuing-growth census-holdout forecast; not independent neutral calibration"))
    return pd.DataFrame(rows)


def _eval_individual_linkage(df_ind, qc, high_sp, min_required=2):
    """QC (species,pair_id) inventory-validated linkage across unique high species."""
    out = dict(schema_valid=df_ind is not None, n_unique_high_species=len(high_sp),
               n_high_mask_rows=None, linkage_required="pair_id->individual_id",
               assembly_pair_count_is_not_individual_count=True,
               null_or_irrelevant_columns_ignored=True, qc_inventory_used=True,
               species_pair_association_required=True)
    if df_ind is None:
        out.update(min_distinct_individuals_per_high_species=0,
                   n_species_with_2plus_individuals=0, n_qc_pairs_validated=0,
                   min_analyzed_qc_pairs_per_high_species=0,
                   passes_criterion=False, test_status="computed_required_data_absent",
                   decision="not testable: no validated pair-to-individual table")
        return out, False
    hi = sorted(set(high_sp))
    qc_hi = qc[qc["species"].isin(hi)].copy()
    qc_pairs_by_sp = {sp: set(sub["pair_id"].astype(str))
                      for sp, sub in qc_hi.groupby("species")}
    qc_tuples = {(sp, pid) for sp, pids in qc_pairs_by_sp.items() for pid in pids}
    df = df_ind[df_ind["species"].isin(hi)].copy()
    df["paired"] = True
    df["pair_id"] = df["pair_id"].astype(str).str.strip()
    df["individual_id"] = df["individual_id"].astype(str).str.strip()
    valid_rows = []
    for _, row in df.iterrows():
        sp, pid = str(row["species"]).strip(), str(row["pair_id"])
        iid = str(row["individual_id"]).strip()
        if (sp, pid) in qc_tuples and iid.lower() != "nan" and len(iid) > 0:
            valid_rows.append((sp, pid, iid))
    vr = pd.DataFrame(valid_rows, columns=["species", "pair_id", "individual_id"])
    if len(vr):
        pair_consistency = vr.groupby(["species", "pair_id"])["individual_id"].nunique()
        consistent = bool((pair_consistency == 1).all())
        ids = {sp: set(sub["individual_id"]) for sp, sub in vr.groupby("species")}
        n_qc_pairs = int(vr.groupby("species")["pair_id"].nunique().sum())
    else:
        consistent = False; ids = {}; n_qc_pairs = 0
    qc_pair_counts = {sp: len(pids) for sp, pids in qc_pairs_by_sp.items()}
    min_ind = min((len(ids.get(sp, set())) for sp in hi), default=0)
    min_pairs = min((int(qc_pair_counts.get(sp, 0)) for sp in hi), default=0)
    out.update(n_qc_pairs_validated=n_qc_pairs,
               n_species_with_individual_map=len(ids),
               n_species_with_2plus_individuals=sum(1 for sp in hi if len(ids.get(sp, set())) >= 2),
               min_distinct_individuals_per_high_species=int(min_ind),
               min_analyzed_qc_pairs_per_high_species=int(min_pairs),
               pair_individual_consistency=consistent,
               coverage=float(len(ids) / max(len(hi), 1)),
               species_rotated_or_missing_pairs_rejected=int(len(df) - len(vr)))
    all_species = all(sp in ids for sp in hi)
    passes = bool(consistent and all_species and min_pairs >= min_required and
                  _individual_replication_criterion(ids, min_required=min_required))
    if passes:
        status, decision = "computed_criterion_met", "criterion_met"
    elif len(vr) > 0:
        status, decision = "computed_criterion_not_met", "criterion not met: QC-validated same-species pairs lack >=2 pairs and >=2 distinct individuals for every high species"
    else:
        status, decision = "computed_criterion_not_met", "criterion not met: no mapping rows match exact (species,pair_id) QC associations"
    out.update(passes_criterion=passes, test_status=status, decision=decision)
    return out, passes

def _eval_mutation_calibration(df_mu, high_set, cb_sum, hc, registry=None):
    out = dict(schema_valid=df_mu is not None, min_mu_for_perfect_negative_covariance={
        f"{r['mask']}|{r['comparator']}": float(r["min_mu_sd_perfect_negative_covariance"])
        for _, r in cb_sum.iterrows()})
    if df_mu is None:
        out.update(passes_criterion=False, test_status="computed_required_data_absent",
                   decision="not testable: no validated independent mutation table")
        return out, False
    raw = df_mu[df_mu["species"].isin(high_set)].copy()
    prov_ok, prov_bad = _provenance_valid(raw)
    out["provenance_violations"] = int(prov_bad)
    df = _canonical_calibration(raw, ["mutation_rate"],
                                include_cols=["independent_of_diversity", "independent_source"])
    if len(df):
        label_ok = df["independent_source"].map(_independent_label_valid)
        if not bool(label_ok.all()):
            out.update(passes_criterion=False, test_status="computed_criterion_not_met",
                       decision="criterion not met: mutation calibration independent_source label not in exact allowlist")
            return out, False
        df = df[df["independent_of_diversity"].isin(["true", "1", "yes"]) & label_ok]
        df = df[np.isfinite(df["mutation_rate"]) & (df["mutation_rate"] > 0)].reset_index(drop=True)
    lineage_ok = _lineage_valid(df, ["mutation_rate"], registry, ["independent_of_diversity", "independent_source"])
    out["lineage_valid"] = bool(lineage_ok)
    if not prov_ok:
        out.update(passes_criterion=False, test_status="computed_criterion_not_met",
                   decision="criterion not met: mutation calibration lacks valid independent provenance (allowlisted source_type, DOI/URL/accession reference, true independence)")
        return out, False
    # Deduplicate only canonical authenticated columns; independent_source already case-normalized above.
    if len(df):
        df = df.drop_duplicates(subset=["species", "mutation_rate", "independent_source",
                                        "independent_of_diversity", "source_type", "source_reference",
                                        "lineage_id"])
    df = df.assign(log_rate=np.log10(df["mutation_rate"].to_numpy(float))).groupby("species", as_index=False).agg(
        log_rate=("log_rate", "mean"))
    df["mutation_rate"] = 10.0 ** df["log_rate"]
    cov = float(df["species"].nunique() / max(len(high_set), 1))
    sigma_mu = float(np.std(df["log_rate"].to_numpy(float), ddof=1)) if len(df) > 1 else 0.0
    # Slope restoration: log10(pi/mu) vs log10(Nc) among unique high species.
    slopes = {}; raw_slopes = {}; slope_improvements = {}
    if len(df):
        for mask in ("legacy_primary", "current_paf_matched"):
            hm = hc[hc["mask"] == mask].merge(df[["species", "mutation_rate"]], on="species", how="inner")
            if hm["species"].nunique() >= 3:
                x = np.log10(hm["nc"].to_numpy(float))
                y_raw = np.log10(hm["pi_total"].to_numpy(float))
                y_norm = np.log10(hm["pi_total"].to_numpy(float) / hm["mutation_rate"].to_numpy(float))
                raw_slope = float(np.polyfit(x, y_raw, 1)[0])
                norm_slope = float(np.polyfit(x, y_norm, 1)[0])
                raw_slopes[mask] = raw_slope; slopes[mask] = norm_slope
                slope_improvements[mask] = norm_slope - raw_slope
    out.update(n_high_species=int(df["species"].nunique()), coverage=cov,
               measured_log10_mutation_rate_sd=sigma_mu,
               raw_census_slopes=raw_slopes,
               mutation_normalized_census_slopes=slopes,
               mutation_slope_improvements=slope_improvements)
    if df["species"].nunique() < len(high_set):
        out.update(passes_criterion=False, test_status="computed_required_data_absent",
                   decision="required data absent: incomplete independent mutation species coverage")
        return out, False
    required_rho = {}
    ok_all = bool(sigma_mu > 0 and len(slopes) == 2 and
                  all(slopes[m] > 0 and slopes[m] > raw_slopes[m] + SLOPE_IMPROVEMENT_MARGIN for m in slopes))
    if sigma_mu > 0:
        for _, r in cb_sum.iterrows():
            obs_var = float(r["high_resid_sd"]) ** 2; low_var = float(r["lower_resid_sd"]) ** 2
            cov_req = (obs_var - low_var - sigma_mu ** 2) / 2.0
            rho_req = cov_req / (float(r["lower_resid_sd"]) * sigma_mu)
            key = f"{r['mask']}|{r['comparator']}"
            required_rho[key] = dict(cov_required=cov_req, rho_required=rho_req,
                                     feasible=bool(abs(rho_req) <= 1.0),
                                     meets_min_sd=bool(sigma_mu >= float(r["min_mu_sd_perfect_negative_covariance"])))
            ok_all = ok_all and abs(rho_req) <= 1.0 and sigma_mu >= float(r["min_mu_sd_perfect_negative_covariance"])
    out["required_covariance_at_measured_sd"] = required_rho
    passes = bool(ok_all and lineage_ok)
    status = "computed_criterion_met" if passes else "computed_criterion_not_met"
    if ok_all and not lineage_ok:
        decision = "criterion not met: independent calibration lineage not validated"
    else:
        decision = "criterion_met" if passes else "criterion not met: measured dispersion/feasibility or positive normalized census slope requirement failed"
    out.update(passes_criterion=passes, test_status=status, decision=decision)
    return out, passes


def _eval_linked_selection(df_link, high_set):
    out = dict(schema_valid=df_link is not None,
               min_high_species_with_paired_within_species_contrast=1)
    if df_link is None:
        out.update(passes_criterion=False, test_status="computed_required_data_absent",
                   decision="not testable: no validated high-census recombination contrast table")
        return out, False
    df = df_link[df_link["species"].isin(high_set)].copy()
    df["recombination_metric"] = pd.to_numeric(df["recombination_metric"], errors="coerce")
    df["compression_metric"] = pd.to_numeric(df["compression_metric"], errors="coerce")
    if len(df) and not bool((np.isfinite(df["recombination_metric"]) &
                             np.isfinite(df["compression_metric"])).all()):
        out.update(passes_criterion=False, test_status="computed_criterion_not_met",
                   decision="criterion not met: nonfinite recombination/compression measurements")
        return out, False
    df = df.drop_duplicates(subset=["species", "recombination_class", "recombination_metric", "compression_metric"])
    details = {}
    for sp, sub in df.groupby("species"):
        cls = sub["recombination_class"].astype(str)
        low = sub[cls == "low"]; high = sub[cls == "high"]
        if len(low) > 0 and len(high) > 0:
            lr = float(low["recombination_metric"].mean()); hr = float(high["recombination_metric"].mean())
            lc = float(low["compression_metric"].mean()); hc = float(high["compression_metric"].mean())
            details[str(sp)] = dict(low_recomb=lr, high_recomb=hr,
                                    low_minus_high_compression=lc - hc,
                                    recomb_class_ordered=bool(hr > lr),
                                    compression_ordered=bool(lc - hc > 0))
    n_paired = len(details)
    all_order = bool(n_paired >= 1 and all(d["recomb_class_ordered"] and d["compression_ordered"]
                                           for d in details.values()))
    passes = all_order
    if len(df) == 0:
        out.update(n_high_species_with_rows=0, passes_criterion=False,
                   test_status="computed_required_data_absent",
                   decision="required data absent: alignment table has no rows matching high-census species")
        return out, False
    out.update(n_high_species_with_rows=int(df["species"].nunique()),
               n_high_species_with_both_low_high_classes=n_paired,
               paired_details=details,
               passes_criterion=passes,
               test_status=("computed_criterion_met" if passes else "computed_criterion_not_met"),
               decision=("criterion_met" if passes else
                         ("criterion not met: no paired species" if n_paired == 0 else
                          "criterion not met: identical/incorrectly ordered recombination metrics or any paired species shows opposite compression")))
    return out, passes

def _eval_demography(df_dem, high_set, registry=None):
    out = dict(schema_valid=df_dem is not None, local_untracked_psmc_directories_used=False)
    if df_dem is None:
        out.update(passes_criterion=False, test_status="computed_required_data_absent",
                   decision="not testable: no validated tracked demographic trajectory table")
        return out, False
    raw = df_dem[df_dem["species"].isin(high_set)].copy()
    prov_ok, prov_bad = _provenance_valid(raw)
    out["provenance_violations"] = int(prov_bad)
    df = _canonical_calibration(raw, ["census_scale", "ancestry_scale"],
                                include_cols=["independent_of_diversity"])
    if len(df):
        df = df[df["independent_of_diversity"].isin(["true", "1", "yes"])]
        df = df[np.isfinite(df["census_scale"]) & np.isfinite(df["ancestry_scale"]) &
                (df["census_scale"] > 0) & (df["ancestry_scale"] > 0)].reset_index(drop=True)
    lineage_ok = _lineage_valid(df, ["census_scale", "ancestry_scale"], registry, ["independent_of_diversity"])
    out["lineage_valid"] = bool(lineage_ok)
    if not prov_ok:
        out.update(passes_criterion=False, test_status="computed_criterion_not_met",
                   decision="criterion not met: demographic trajectories lack valid independent provenance")
        return out, False
    slopes = {}
    for sp, sub in df.groupby("species"):
        if sub["census_scale"].nunique() >= 2:
            sl = float(np.polyfit(np.log10(sub["census_scale"]), np.log10(sub["ancestry_scale"]), 1)[0])
            if np.isfinite(sl):
                slopes[str(sp)] = sl
    med = float(np.median(list(slopes.values()))) if slopes else np.nan
    coverage_ok = bool(df["species"].nunique() == len(high_set) and len(slopes) == len(high_set))
    passes = bool(coverage_ok and np.isfinite(med) and med < 1.0 - 1e-6 and lineage_ok)
    out.update(lineage_valid=bool(lineage_ok), n_high_species=int(df["species"].nunique()),
               coverage=float(df["species"].nunique() / max(len(high_set), 1)),
               n_species_with_slope=len(slopes),
               median_log_ancestry_slope=med,
               passes_criterion=passes,
               test_status=("computed_criterion_met" if passes else
                            ("computed_criterion_not_met" if coverage_ok else "computed_required_data_absent")),
               decision=("criterion_met" if passes else
                         ("criterion not met: median ancestry log slope >= 1 or independent lineage not validated" if coverage_ok else
                          "required data absent: coverage incomplete")))
    return out, passes


def _eval_gbgc(df_gb, high_set):
    out = dict(schema_valid=df_gb is not None, prior_model_outcomes_used_as_gate=False,
               requires_gc_conserving_passenger_evidence=True)
    if df_gb is None:
        out.update(passes_criterion=False, test_status="computed_required_data_absent",
                   decision="not tested: no validated direct conversion-exposure table; prior model rejection is context only")
        return out, False
    df = df_gb[df_gb["species"].isin(high_set)].copy()
    for c in ["conversion_exposure", "gc_changing_share", "gc_conserving_passenger_metric"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df[c] if False else None
    df = df.replace([np.inf, -np.inf], np.nan)
    df = df.dropna(subset=["conversion_exposure", "gc_changing_share", "gc_conserving_passenger_metric"])
    # Deduplicate identical observations so row duplication cannot alter aggregation.
    df = df.drop_duplicates(subset=["species", "conversion_exposure", "gc_changing_share",
                                    "gc_conserving_passenger_metric"])
    # Aggregate to one independent observation per unique species first.
    if len(df):
        df = df.groupby("species", as_index=False).agg(
            conversion_exposure=("conversion_exposure", "mean"),
            gc_changing_share=("gc_changing_share", "mean"),
            gc_conserving_passenger_metric=("gc_conserving_passenger_metric", "median"))
    corr = np.nan; med_pass = np.nan
    if len(df) >= 3 and df["species"].nunique() == len(high_set):
        corr = float(np.corrcoef(df["conversion_exposure"], df["gc_changing_share"])[0, 1])
        med_pass = float(np.median(df["gc_conserving_passenger_metric"]))
    coverage_ok = bool(df["species"].nunique() == len(high_set) and len(df) >= 3)
    passes = bool(coverage_ok and np.isfinite(corr) and corr < 0 and
                  np.isfinite(med_pass) and med_pass > 0)
    out.update(n_high_species=int(df["species"].nunique()), n_rows=int(len(df)),
               exposure_gc_share_correlation=corr,
               median_gc_conserving_passenger_metric=med_pass,
               coverage=float(df["species"].nunique() / max(len(high_set), 1)),
               passes_criterion=passes,
               test_status=("computed_criterion_met" if passes else
                            ("computed_criterion_not_met" if coverage_ok else "computed_required_data_absent")),
               decision=("criterion_met" if passes else
                         ("criterion not met: exposure-share correlation >= 0 or GC-conserving passenger evidence <= 0"
                          if coverage_ok else "required data absent: coverage incomplete")))
    return out, passes

def _eval_genealogy_calibration(df_gen, high_set, geneal_sens, hc, registry=None):
    """Test indicative G=max(1,4NeM) against observed variance in all four mask-threshold groups."""
    gg = geneal_sens[geneal_sens["row_type"] == "group_effective_units_scenario"].drop_duplicates(["mask", "threshold"])
    g_break = {f"{r['mask']}|{r['threshold']:g}": float(r["g_break_even"]) for _, r in gg.iterrows()}
    hsp = geneal_sens[geneal_sens["row_type"] == "high_species_effective_units_scenario"]
    hsp = hsp[hsp["G"] == 1].drop_duplicates(["mask", "threshold", "species"])
    out = dict(schema_valid=df_gen is not None, g_break_even=g_break,
               assumed_mapping="G_s=min(B_eff_s,max(1,4*Ne_s*M_s)); relationship assumption-qualified, not established")
    if df_gen is None:
        out.update(passes_criterion=False, test_status="computed_required_data_absent",
                   decision="operational only: no validated independent map/Ne calibration table")
        return out, False
    raw = df_gen[df_gen["species"].isin(high_set)].copy()
    prov_ok, prov_bad = _provenance_valid(raw)
    df = _canonical_calibration(raw, ["genetic_map_length_M", "Ne"],
                                include_cols=["independent_of_diversity", "Ne_source"])
    if len(df):
        df = df[df["independent_of_diversity"].isin(["true", "1", "yes"])]
        df = df[np.isfinite(df["genetic_map_length_M"]) & np.isfinite(df["Ne"])].reset_index(drop=True)
    lineage_ok = _lineage_valid(df, ["genetic_map_length_M", "Ne"], registry, ["independent_of_diversity", "Ne_source"])
    out["lineage_valid"] = bool(lineage_ok)
    src = df["Ne_source"].astype(str).str.lower() if len(df) else pd.Series(dtype=str)
    formula_bad = src.str.contains("pi_total|4\\s*\\*?\\s*mu|circular|diversity|heterozygosity|observed_pi|psmc_from_pi|[πμ]", regex=True)
    label_bad = ~df["Ne_source"].map(_independent_label_valid)
    violations = int(prov_bad + formula_bad.sum() + label_bad.sum()) if prov_ok else int(prov_bad)
    out["independence_required"] = True
    out["independence_violations"] = int(violations)
    if (not prov_ok) or formula_bad.any() or label_bad.any():
        out.update(passes_criterion=False, test_status="computed_criterion_not_met",
                   decision="criterion not met: Ne calibration lacks validated auditable independent provenance")
        return out, False
    # Duplicate-safe calibration rows: exact duplicates collapse; conflicting species rows fail.
    df = df.drop_duplicates(subset=["species", "genetic_map_length_M", "Ne", "Ne_source",
                                    "source_type", "source_reference", "independent_of_diversity"])
    if df["species"].duplicated().any():
        out.update(passes_criterion=False, test_status="computed_criterion_not_met",
                   decision="criterion not met: conflicting duplicate calibration rows for a species")
        return out, False
    # Numeric anti-circularity: per mask, cross-mask median, each response; exact or integer-rounded affine.
    def _check_circ(resp_vals, label):
        j = df.set_index("species")["Ne"].reindex(resp_vals.index).dropna()
        if len(j) >= 3:
            x = resp_vals.reindex(j.index).to_numpy(float)
            y = j.to_numpy(float)
            if _is_affine_circular(y, x):
                out.update(passes_criterion=False, test_status="computed_criterion_not_met",
                           decision=f"criterion not met: Ne is an affine/rounded function of observed {label}")
                return True
        return False
    for resp in ("pi_total", "pi_ch", "pi_co"):
        cross = hc.groupby("species")[resp].median()
        if _check_circ(cross, f"cross-mask median {resp}"):
            return out, False
        for mask in ("legacy_primary", "current_paf_matched"):
            rv = hc[hc["mask"] == mask].groupby("species")[resp].median()
            if _check_circ(rv, f"{mask} {resp}"):
                return out, False
    df = df[(df["genetic_map_length_M"] > 0) & (df["Ne"] > 0)].dropna()
    df["C_4NeM"] = 4.0 * df["Ne"] * df["genetic_map_length_M"]
    cov_ok = bool(df["species"].nunique() == len(high_set) and len(df) == len(high_set))
    group_checks = {}
    all_ok = cov_ok
    if cov_ok:
        for key in sorted(g_break):
            mask, th = key.split("|"); th = float(th)
            grp_obs = gg[(gg["mask"] == mask) & (gg["threshold"] == th)]
            if len(grp_obs) == 0:
                all_ok = False; continue
            obs = float(grp_obs.iloc[0]["observed_log_var"])
            sp_rows = hsp[(hsp["mask"] == mask) & (hsp["threshold"] == th)].merge(
                df[["species", "C_4NeM"]], on="species", how="inner")
            if len(sp_rows) < 1:
                all_ok = False; continue
            G_s = np.minimum(sp_rows["b_eff_min"].to_numpy(float),
                             np.maximum(1.0, sp_rows["C_4NeM"].to_numpy(float)))
            phi_s = sp_rows["b_eff_min"].to_numpy(float) / G_s
            pred = float(np.mean(sp_rows["technical_proxy_var"].to_numpy(float) +
                                 phi_s * sp_rows["genomic_proxy_var"].to_numpy(float)))
            ok = bool(pred <= obs + 1e-12)
            group_checks[key] = dict(observed_var=obs, predicted_mean_var=pred,
                                     n_species=int(len(sp_rows)), passes=ok)
            all_ok = all_ok and ok
    med_c = float(df["C_4NeM"].median()) if len(df) else np.nan
    passes = bool(all_ok and lineage_ok)
    out.update(lineage_valid=bool(lineage_ok), n_high_species=int(df["species"].nunique()),
               coverage=float(df["species"].nunique() / max(len(high_set), 1)),
               derived_C_median_4NeM=med_c, group_checks=group_checks,
               passes_criterion=passes,
               test_status=("computed_criterion_met" if passes else
                            ("computed_criterion_not_met" if cov_ok else "computed_required_data_absent")),
               decision=("criterion_met" if passes else
                         ("criterion not met: predicted measurement variance exceeds observed or independent lineage not validated"
                          if cov_ok else "required data absent: coverage incomplete")))
    return out, passes

def _upper_edge_mask_support_valid(upper_edge):
    if upper_edge is None or len(upper_edge) != 2:
        return False
    if "mask" not in upper_edge.columns or "passes_criterion" not in upper_edge.columns:
        return False
    masks = ("legacy_primary", "current_paf_matched")
    if set(upper_edge["mask"].astype(str)) != set(masks) or upper_edge["mask"].nunique() != 2:
        return False
    vals = list(upper_edge["passes_criterion"])
    return bool(all(isinstance(v, (bool, np.bool_)) and not pd.isna(v) for v in vals))


def _upper_edge_supported(upper_edge):
    if not _upper_edge_mask_support_valid(upper_edge):
        return False
    if "calibration_valid" in upper_edge.columns and not upper_edge["calibration_valid"].map(
            lambda v: isinstance(v, (bool, np.bool_)) and bool(v)).all():
        return False
    return bool(all(bool(v) for v in upper_edge["passes_criterion"]))


def _upper_edge_consistency(upper_edge):
    if not _upper_edge_mask_support_valid(upper_edge):
        return False
    if "calibration_valid" in upper_edge.columns and not upper_edge["calibration_valid"].map(
            lambda v: isinstance(v, (bool, np.bool_)) and bool(v)).all():
        return False
    if not np.isfinite(upper_edge[["calibrated_p_value", "calibrated_null_T_q95",
                                    "range_ratio"]].to_numpy(float)).all():
        return False
    vals = list(upper_edge["passes_criterion"])
    expected = ((upper_edge["calibrated_p_value"].astype(float) <= 0.05) &
                (upper_edge["range_ratio"].astype(float) <= 0.95)).tolist()
    return bool(all(isinstance(v, (bool, np.bool_)) and bool(v) == bool(e)
                    for v, e in zip(vals, expected)))


def _finite_range_decision(comp_p, src_p, int_cov, neg_frac, upper_edge):
    masks = ("legacy_primary", "current_paf_matched")
    missing = [m for m in masks if m not in comp_p or m not in src_p or
               m not in int_cov or m not in neg_frac]
    persist_base = _compression_persistence_criterion(
        [comp_p[m] for m in masks if m in comp_p],
        [src_p[m] for m in masks if m in src_p],
        [int_cov[m] for m in masks if m in int_cov],
        [neg_frac[m] for m in masks if m in neg_frac], 0.05, 0.50)
    upper_ok = _upper_edge_supported(upper_edge)
    persist_ok = bool(persist_base and upper_ok and len(missing) == 0)
    return dict(persist_ok=persist_ok, persist_base=bool(persist_base),
                upper_ok=upper_ok, missing_masks=missing,
                test_status=("computed_criterion_met" if persist_ok else
                             "computed_criterion_not_met"),
                decision=("criterion_met" if persist_ok else
                          "not discriminated: composition/source/coverage/extrapolation/upper-edge criterion not met"))


def _discrimination_criteria(g, gc, hc, clade_matched, source_sens,
                             interval_sens, comp_bounds, geneal_sens, covar,
                             qc, upper_edge) -> pd.DataFrame:
    """Data-evaluated discrimination tests using parsed tracked tables and QC inventory."""
    rows = []
    masks = ["legacy_primary", "current_paf_matched"]
    tracked = _tracked_repo_files()
    registry = _load_independence_registry()
    high_sp = sorted(set(hc["species"])); high_set = set(high_sp)
    # 1. Compression/orientation criterion.
    rew = clade_matched[clade_matched["comparator"] == "clade_proportion_reweighted"].set_index("mask")
    srcm = source_sens[source_sens["analysis"] == "lower_matched_high_source_groups"].set_index("mask")
    cov_int = interval_sens.groupby("mask")["high_1e9_interval_coverage"].min()
    cv_model = covar[covar["model"] == "logNc+logMass+clade"]
    neg_frac = dict(zip(cv_model["mask"].astype(str),
                        cv_model["high_resid_n_negative"] / cv_model["high_resid_n"]))
    comp_p = {m: float(rew.loc[m, "p_le_empirical_trend"]) for m in masks if m in rew.index}
    src_p = {m: float(srcm.loc[m, "p_le_empirical_trend"]) for m in masks if m in srcm.index}
    int_cov = {m: float(cov_int.loc[m]) for m in masks if m in cov_int.index}
    decision = _finite_range_decision(comp_p, src_p, int_cov, neg_frac, upper_edge)
    missing_masks = decision["missing_masks"]
    persist_ok = decision["persist_ok"]
    upper_ok = decision["upper_ok"]
    rows.append(dict(hypothesis="finite_range_compression_vs_extrapolation",
        executable_test="Require lower-tail p<=0.05 under reweighted/source comparators, coverage>=0.50, and no all-negative covariate residuals.",
        computed_statistic=json.dumps(dict(reweighted_clade_p=comp_p, source_matched_p=src_p,
            high_interval_coverage=int_cov, high_resid_negative_fraction=neg_frac,
            upper_edge_metrics=upper_edge.to_dict("records"),
            upper_edge_criterion_met=upper_ok,
            missing_mask_evidence=missing_masks,
            alpha=0.05, min_interval_coverage=0.50, orientation="p_le_alpha_supports_compression"), sort_keys=True),
        threshold_or_requirement="all masks present; all p<=0.05; coverage>=0.50; negative fraction<1.0; calibrated upper-edge supported",
        passes_criterion=bool(persist_ok),
        test_status=decision["test_status"],
        decision=decision["decision"]))
    # 2. Linked selection.
    df, src = _load_validated_tracked_table(tracked, ["results/vgp500/v1/high_census_recombination_contrast.tsv"],
                                            ["species", "recombination_class", "recombination_metric", "compression_metric"])
    st, ok = _eval_linked_selection(df, high_set); st["data_source"] = src
    rows.append(dict(hypothesis="linked_selection_interference",
        executable_test="Require parsed paired within-species low/high recombination contrast covering >=1 high species; low-class compression > high-class compression.",
        computed_statistic=json.dumps(st, sort_keys=True),
        threshold_or_requirement=">=1 high species with both low/high classes, low recomb < high recomb, and all paired species low-minus-high compression>0; no matching species=required_data_absent",
        passes_criterion=bool(ok), test_status=st["test_status"], decision=st["decision"]))
    # 3. Mutation compensation.
    df, src = _load_validated_tracked_table(tracked, ["results/vgp500/v1/independent_mutation_rates.tsv"],
                                            ["species", "mutation_rate", "independent_source", "independent_of_diversity",
                                             "source_type", "source_reference", "lineage_id"])
    cb_sum = comp_bounds[comp_bounds["scenario_type"] == "summary"]
    st, ok = _eval_mutation_calibration(df, high_set, cb_sum, hc, registry); st["data_source"] = src
    rows.append(dict(hypothesis="mutation_rate_life_history_compensation",
        executable_test="Parse independent mutation rates for all 9 unique high species with allowlisted source provenance; compute species-aggregated log-rate SD, required covariance/rho, and require mutation-normalized census slope strictly greater than raw slope and >0 in both masks.",
        computed_statistic=json.dumps(st, sort_keys=True),
        threshold_or_requirement="9 unique species covered; valid source_type/source_reference/independent_of_diversity and independent_source label; measured SD>0; sigma_mu>=min_mu and |rho|<=1; normalized slope > raw slope and >0 in both masks; incomplete coverage=required_data_absent",
        passes_criterion=bool(ok), test_status=st["test_status"], decision=st["decision"]))
    # 4. Demography.
    df, src = _load_validated_tracked_table(tracked, ["results/vgp500/v1/independent_demographic_trajectories.tsv"],
                                            ["species", "census_scale", "ancestry_scale", "source_type", "source_reference", "independent_of_diversity", "lineage_id"])
    st, ok = _eval_demography(df, high_set, registry); st["data_source"] = src
    rows.append(dict(hypothesis="reproductive_skew_demography",
        executable_test="Parse tracked trajectories for 9 unique high species with allowlisted independent provenance; estimate per-species log-log ancestry slopes and require median slope <1-1e-6; valid slope>=1-1e-6 is criterion_not_met.",
        computed_statistic=json.dumps(st, sort_keys=True),
        threshold_or_requirement="9 species covered with slopes and valid provenance; median log ancestry slope <1 - 1e-6",
        passes_criterion=bool(ok), test_status=st["test_status"], decision=st["decision"]))
    # 5. gBGC direct exposure only.
    df, src = _load_validated_tracked_table(tracked, ["results/vgp500/v1/direct_conversion_exposure.tsv"],
                                            ["species", "conversion_exposure", "gc_changing_share",
                                             "gc_conserving_passenger_metric"])
    dec = json.loads((ROOT / "analysis" / "plateau_stage4" / "stage4_decision.json").read_text())
    near = pd.read_csv(ROOT / "analysis" / "plateau_stage3" / "stage3_near_optimal.tsv", sep="\t")
    st, ok = _eval_gbgc(df, high_set); st["data_source"] = src
    st.update(context_stage4_overall=dec.get("overall"), context_stage4_strict_overall=dec.get("strict_overall"),
              context_stage3_k0_within_near=int(near["k0_within_near"].sum()), context_stage3_fits=len(near),
              prior_model_outcomes_used_as_gate=False)
    rows.append(dict(hypothesis="repair_linked_gBGC",
        executable_test="Parse direct conversion-exposure/linked-passenger table for 9 unique high species and require negative exposure-share correlation; prior model rejections are context only.",
        computed_statistic=json.dumps(st, sort_keys=True),
        threshold_or_requirement="species-level aggregation; 9 unique species covered; exposure-share correlation<0; median GC-conserving passenger metric>0; prior model outcome not a gate",
        passes_criterion=bool(ok), test_status=st["test_status"], decision=st["decision"]))
    # 6. Individual linkage with QC inventory.
    df, src = _load_validated_tracked_table(tracked, ["results/vgp500/v1/individual_pair_map.tsv"],
                                            ["species", "pair_id", "individual_id"])
    st, ok = _eval_individual_linkage(df, qc, high_sp, min_required=2)
    st["data_source"] = src; st["n_high_mask_rows"] = int(len(hc))
    rows.append(dict(hypothesis="individual_representativeness",
        executable_test="Validate tracked pair_id->individual_id table against actual qc inventory; require >=2 distinct individuals and >=2 analyzed QC pairs for every one of 9 unique high species (not 18 mask rows).",
        computed_statistic=json.dumps(st, sort_keys=True),
        threshold_or_requirement="9 unique high species; QC-matched pair IDs; consistent mapping; min distinct individuals and min QC pairs >=2",
        passes_criterion=bool(ok), test_status=st["test_status"], decision=st["decision"]))
    # 7. Genealogy calibration using C=4NeM.
    df, src = _load_validated_tracked_table(tracked, ["results/vgp500/v1/independent_map_ne_calibration.tsv"],
                                            ["species", "genetic_map_length_M", "Ne", "Ne_source", "independent_of_diversity",
                                             "source_type", "source_reference", "lineage_id"])
    gg = geneal_sens[geneal_sens["row_type"] == "group_effective_units_scenario"].drop_duplicates(["mask", "threshold"])
    g_break = {f"{r['mask']}|{r['threshold']:g}": float(r["g_break_even"]) for _, r in gg.iterrows()}
    tech_frac = {f"{r['mask']}|{r['threshold']:g}": float(r["technical_fraction"]) for _, r in gg.iterrows()}
    st, ok = _eval_genealogy_calibration(df, high_set, geneal_sens, hc, registry); st["data_source"] = src; st["technical_fraction"] = tech_frac
    rows.append(dict(hypothesis="genealogical_replication",
        executable_test="Parse map/Ne table for 9 unique high species with allowlisted independent provenance; assume G=min(B_eff,max(1,4NeM)) and require predicted group measurement variance<=observed in all four mask-threshold groups.",
        computed_statistic=json.dumps(st, sort_keys=True),
        threshold_or_requirement="9 unique species covered; Ne_source + independent_of_diversity=true (circular rejected); assumption-qualified G=min(B_eff,max(1,4NeM)); predicted group variance<=observed in all four mask-threshold groups",
        passes_criterion=bool(ok), test_status=st["test_status"], decision=st["decision"]))
    return pd.DataFrame(rows)

def _rejection_scope(null, hc):
    near = pd.read_csv(ROOT / "analysis/plateau_stage3/stage3_near_optimal.tsv", sep="\t")
    boot = pd.read_csv(ROOT / "analysis/plateau_stage3/stage3_bootstrap_summary.tsv", sep="\t")
    dec = json.loads((ROOT / "analysis/plateau_stage4/stage4_decision.json").read_text())
    b_leg = boot[(boot["mask"] == "legacy_primary") & (boot["split"] == "full_sample")].iloc[0]
    b_cur = boot[(boot["mask"] == "current_paf_matched") & (boot["split"] == "full_sample")].iloc[0]
    rows = [
        dict(claim="empirical high-census concentration and common upper edge",
             source="Stage 1 v7 / Stage 3 / Stage 4 descriptive data",
             evidence=(f"Primary census rows n=256 legacy / n=255 current; Nc>=1e9: 9 legacy, 9 current; "
                       f"Nc>=1e10: 5 legacy, 5 current; concentration and null diagnostics in stage1 outputs; "
                       "sample maximum treated only descriptively"),
             classification="descriptive_pattern_supported_not_falsified_by_prior_rejection"),
        dict(claim="Stage 3 fitted cap / cap-fraction predictive requirement",
             source="analysis/plateau_stage3/stage3_near_optimal.tsv, stage3_k_profiles.tsv, stage3_bootstrap_summary.tsv",
             evidence=(f"k=0 within 1% near-optimal in {int(near.k0_within_near.sum())}/{len(near)} fixed fits; "
                       f"bootstrap full-grid near-optimal k=0 fractions {b_leg.frac_k0_within_near:.3f} legacy / "
                       f"{b_cur.frac_k0_within_near:.3f} current"),
             classification="weakly_identified_and_not_supported_as_predictive_requirement"),
        dict(claim="Stage 4 restricted conditional logit-p share-slope correction",
             source="analysis/plateau_stage4/stage4_decision.json",
             evidence=(f"frozen decision overall={dec.get('overall')}; strict_overall={dec.get('strict_overall')}; "
                       "threshold-holdout pi_co coverage remains below nominal; component/harm rules not satisfied"),
             classification="rejected_as_predictive_correction"),
        dict(claim="universal asymptotic ceiling / exact functional form",
             source="Stage 3/4 and Stage 1 descriptive scope",
             evidence=("high-census compression is empirically strong, but few high-census species and extrapolation-sensitive "
                       "coverage leave exact asymptote and variance law unidentified; prior rejections constrain specific models"),
             classification="not_identified"),
        dict(claim="biological or causal mechanism",
             source="Stage 3/4 model-relative diagnostics and Stage 1 v7 phylogenetic/covariate/composition/interval sensitivities",
             evidence=("observational covariance, clade/covariate proxies and empirical lower-census trend are not an independent "
                       "mutation/demography/phylogenetic mechanism test; all nine high-census covariate-model residuals are negative "
                       "with census explaining most residual variance, indicating systematic extrapolation rather than removal of compression; "
                       "model-relative attribution only"),
             classification="not_identified"),
        dict(claim="audit rejections during prior stages",
             source="goal audit history and Stage 3/4 validation records",
             evidence=("rejections concerned reproducibility, validation, bootstrap keys, provenance and reporting accuracy; "
                       "approved after correction; procedural not biological falsification"),
             classification="procedural_not_biological_falsification")]
    return pd.DataFrame(rows)


def _psd_check_largest_sequence(path: str, L: int = PRIMARY_LAG_MAX) -> dict:
    """Numerically check PSD of the weighted Bartlett kernel on the largest sequence."""
    try:
        d = _read_win(Path(path))
        core = _classify_core(d)
        d = core[core["aligned"] > 0].copy()
        if len(d) == 0:
            return dict(n_bins_largest=0, n_sequences=0,
                        psd_min_eigen=np.nan, psd_pass=False)
        d["bin"] = np.floor(d["start"].to_numpy(float) / 1_000_000.0).astype(np.int64)
        a = d.groupby(["seq", "bin"], as_index=False)[["aligned", "mm"]].sum()
        a = a[a["aligned"] > 0].copy()
        if len(a) == 0:
            return dict(n_bins_largest=0, n_sequences=0,
                        psd_min_eigen=np.nan, psd_pass=False)
        counts = a.groupby("seq").size()
        seq = counts.idxmax()
        q = a[a["seq"] == seq].sort_values("bin")
        bins = q["bin"].to_numpy(float)
        w = q["aligned"].to_numpy(float) / float(a["aligned"].sum())
        diff = np.abs(bins[:, None] - bins[None, :])
        kern = np.where(diff <= L, 1.0 - diff / (L + 1.0), 0.0)
        K = kern * np.outer(w, w)
        eig = np.linalg.eigvalsh(K)
        min_eig = float(np.min(eig))
        return dict(n_bins_largest=int(len(q)),
                    n_sequences=int(a["seq"].nunique()),
                    psd_min_eigen=min_eig,
                    psd_pass=bool(min_eig >= -1e-10))
    except Exception as exc:
        return dict(n_bins_largest=0, n_sequences=0,
                    psd_min_eigen=np.nan, psd_pass=False,
                    error=str(exc))


def main():
    design = json.loads((OUT / "stage1_design.json").read_text())
    manifest_path = OUT / "stage1_required_windows.tsv"
    if not manifest_path.exists():
        raise RuntimeError("Required-window manifest is missing; cannot run without checking required inputs")
    existing_manifest = pd.read_csv(manifest_path, sep="\t").sort_values(["mask", "file_name"]).reset_index(drop=True)
    window_dirs = {"legacy_primary": LEGACY_WINDOW_DIR, "current_paf_matched": CURRENT_WINDOW_DIR}
    missing_req = _missing_required_windows(existing_manifest, window_dirs)
    if missing_req:
        detail = "; ".join(f"{m}: {len(v)} missing (e.g. {v[:3]})" for m, v in missing_req.items())
        raise RuntimeError("Required window files missing before analysis: " + detail)
    g = s1.load_primary()
    gc, gc0, cur = _corrected_current_primary(g)
    primary = {"legacy_primary": g, "current_paf_matched": gc}
    # Covariate audit: compare corrected current values against legacy values.
    legacy_map = gc0.set_index("species")
    cur_map = cur.set_index("species")
    audit = pd.DataFrame({"species": gc["species"].to_numpy()})
    for c in ["aligned", "n_win", "ratio_core", "ts_core", "f_core", "f_fringe", "f_junk"]:
        audit[f"legacy_{c}"] = pd.to_numeric(
            legacy_map.loc[gc["species"], c].to_numpy(), errors="coerce")
        audit[f"current_{c}"] = pd.to_numeric(
            cur_map.loc[gc["species"], c].to_numpy(), errors="coerce")
    for c in ["aligned", "ratio_core", "ts_core"]:
        audit[f"diff_{c}"] = ~np.isclose(audit[f"legacy_{c}"], audit[f"current_{c}"],
                                         equal_nan=True, rtol=0, atol=1e-15)
    audit["diff_any"] = audit[["diff_aligned", "diff_ratio_core", "diff_ts_core"]].any(axis=1)
    qc = pd.read_csv(ROOT / "results/vgp500/v1/pi_per_pair_qc.tsv", sep="\t")
    # 1. Core direction-averaged precision tasks.
    tasks = []
    for mask, df, ddir in (
        ("legacy_primary", g, LEGACY_WINDOW_DIR),
        ("current_paf_matched", gc, CURRENT_WINDOW_DIR),
    ):
        cmap = _candidate_map(set(df.species), ddir, qc)
        repp = dict(zip(df.species, df.pi_total))
        for sp in df.species:
            tasks.append((mask, sp, cmap.get(sp, []), repp[sp]))
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        parts = list(ex.map(_species_window_task, tasks))
    species_rows = [p[0] for p in parts]
    pair_rows = [r for p in parts for r in p[1]]
    direction_rows = [r for p in parts for r in p[2]]
    species = pd.DataFrame(species_rows)
    pairs = pd.DataFrame(pair_rows)
    directions = pd.DataFrame(direction_rows)
    # Manifest comparison must occur before ANY output write.
    req_manifest = (directions[["mask", "window_file"]]
                    .assign(file_name=lambda d: d["window_file"].map(lambda x: Path(str(x)).name))
                    [["mask", "file_name"]]
                    .drop_duplicates().sort_values(["mask", "file_name"]).reset_index(drop=True))
    if not _manifest_matches(existing_manifest, req_manifest):
        raise RuntimeError("Discovered mapped window inventory differs from tracked required-window manifest; refusing to write any outputs")
    species.to_csv(OUT / "stage1_window_mapping_coverage.tsv", sep="\t", index=False)
    species.to_csv(OUT / "stage1_window_precision.tsv", sep="\t", index=False)
    pairs.to_csv(OUT / "stage1_window_pair_precision.tsv", sep="\t", index=False)
    directions.to_csv(OUT / "stage1_window_direction_precision.tsv", sep="\t", index=False)
    req_manifest.to_csv(OUT / "stage1_required_windows.tsv", sep="\t", index=False)
    mask_rows = []
    for _, r in directions.iterrows():
        mask_rows.append(dict(
            mask=r["mask"], species=r["species"], pair_id=r["pair_id"],
            window_file=r["window_file"], spatial_status=r["spatial_status"],
            n_core_blocks=r.get("n_core_blocks", np.nan),
            pi_core_dir=r.get("pi_core_dir", np.nan),
            fixed_block_jackknife_se=r.get("block_jackknife_se", np.nan),
            fixed_block_jackknife_relative_se=r.get("fixed_block_jackknife_relative_se", np.nan),
            mask_reest_n_blocks=r.get("mask_reest_n_blocks", np.nan),
            mask_reest_n_finite_blocks=r.get("mask_reest_n_finite_blocks", np.nan),
            mask_reest_jackknife_se=r.get("mask_reest_jackknife_se", np.nan),
            mask_reest_relative_se=r.get("mask_reest_relative_se", np.nan),
            mask_reest_factor=r.get("mask_reest_factor", np.nan)))
    pd.DataFrame(mask_rows).to_csv(OUT / "stage1_mask_reestimation_sensitivity.tsv",
                                   sep="\t", index=False)
    # Long-format lag-range sensitivity (L=5,10,20 Mb).
    lag_rows = []
    for L in LAG_RANGES:
        for _, r in directions.iterrows():
            lag_rows.append(dict(
                mask=r["mask"], species=r["species"], pair_id=r["pair_id"],
                window_file=r["window_file"], lag_max_mb=int(L),
                spatial_status=r["spatial_status"],
                n_core_bins_used=r.get("n_core_bins_used", np.nan),
                n_supported_lags=r.get("n_supported_lags", np.nan),
                lag1_pair_fraction=r.get("lag1_pair_fraction", np.nan),
                var_hac=r.get(f"var_hac_L{L}", np.nan),
                deff=r.get(f"deff_L{L}", np.nan),
                b_eff=r.get(f"b_eff_L{L}", np.nan),
                se_dir=r.get(f"se_dir_L{L}", np.nan),
                relative_se_dir=r.get(f"relative_se_dir_L{L}", np.nan),
                log10_var_dir=r.get(f"log10_var_dir_L{L}", np.nan)))
    lag_sens = pd.DataFrame(lag_rows)
    lag_sens.to_csv(OUT / "stage1_window_lag_sensitivity.tsv", sep="\t", index=False)
    # 2. Concentration summaries.
    conc_rows = []
    for mask, df in primary.items():
        conc_rows.extend(_concentration(df, mask, design))
    conc = pd.DataFrame(conc_rows)
    conc.to_csv(OUT / "stage1_concentration_summary.tsv", sep="\t", index=False)
    # 3. High-census taxa joined to corrected precision.
    pm = species.set_index(["mask", "species"])
    hc_rows = []
    for mask, df in primary.items():
        for _, r in df[df.nc.to_numpy(float) >= 1e9].iterrows():
            p = pm.loc[(mask, r["species"])]
            hc_rows.append(dict(
                mask=mask, species=r["species"], clade=r.get("clade", ""),
                nc=float(r.nc), pi_total=float(r.pi_total),
                pi_ch=float(r.pi_ch), pi_co=float(r.pi_co),
                log10_pi_total=float(np.log10(r.pi_total)),
                n_directions=int(p["n_directions"]),
                n_directions_estimable=int(p["n_directions_estimable"]),
                n_pairs=int(p.get("n_pairs", 0)),
                reconstructed_pi_total=float(p["reconstructed_pi_total"]),
                reconstructed_abs_error=float(p["reconstructed_abs_error"]),
                precision_status=p["precision_status"],
                n_directions_spatial_ok=int(p["n_directions_spatial_ok"]),
                b_eff_min=float(p["b_eff_min"]) if np.isfinite(p["b_eff_min"]) else np.nan,
                b_eff_mean=float(p["b_eff_mean"]) if np.isfinite(p["b_eff_mean"]) else np.nan,
                deff_min=float(p["deff_min"]) if np.isfinite(p["deff_min"]) else np.nan,
                deff_mean=float(p["deff_mean"]) if np.isfinite(p["deff_mean"]) else np.nan,
                se_total=float(p["se_total"]) if np.isfinite(p["se_total"]) else np.nan,
                relative_se_total=float(p["relative_se_total"]) if np.isfinite(p["relative_se_total"]) else np.nan,
                log10_var_total=float(p["log10_var_total"]) if np.isfinite(p["log10_var_total"]) else np.nan,
                log10_var_within=float(p["log10_var_within"]) if np.isfinite(p["log10_var_within"]) else np.nan,
                log10_var_direction=float(p["log10_var_direction"]) if np.isfinite(p["log10_var_direction"]) else np.nan,
                log10_var_between_pair=float(p["log10_var_between_pair"]) if np.isfinite(p["log10_var_between_pair"]) else np.nan,
                direction_range=float(p["direction_range"]) if np.isfinite(p["direction_range"]) else np.nan,
                within_pair_direction_range_max=float(p["within_pair_direction_range_max"]) if np.isfinite(p["within_pair_direction_range_max"]) else np.nan,
                between_pair_se_component=float(p["between_pair_se_component"]) if np.isfinite(p["between_pair_se_component"]) else np.nan,
                mask_reest_relative_se_max=float(p["mask_reest_relative_se_max"]) if np.isfinite(p["mask_reest_relative_se_max"]) else np.nan,
                fixed_block_jackknife_relative_se_max=float(p["fixed_block_jackknife_relative_se_max"]) if np.isfinite(p["fixed_block_jackknife_relative_se_max"]) else np.nan,
                mask_reest_factor_max=float(p["mask_reest_factor_max"]) if np.isfinite(p["mask_reest_factor_max"]) else np.nan,
                window_files=p["window_files"]))
    hc = pd.DataFrame(hc_rows)
    hc.to_csv(OUT / "stage1_high_census_taxa.tsv", sep="\t", index=False)
    forecast_ev = _forecast_evidence(primary)
    forecast_ev.to_csv(OUT / "stage1_forecast_evidence.tsv", sep="\t", index=False)
    upper_edge, upper_power = _upper_edge_sensitivity(primary)
    upper_edge.to_csv(OUT / "stage1_upper_edge_sensitivity.tsv", sep="\t", index=False)
    upper_power.to_csv(OUT / "stage1_upper_edge_power.tsv", sep="\t", index=False)
    block_cohorts = _block_deletion_cohorts(primary, directions)
    block_cohorts.to_csv(OUT / "stage1_block_deletion_cohorts.tsv", sep="\t", index=False)
    census_null, census_null_summary = _census_proxy_neutral_null(primary)
    census_null.to_csv(OUT / "stage1_census_neutral_null.tsv", sep="\t", index=False)
    census_null_summary.to_csv(OUT / "stage1_census_neutral_null_summary.tsv", sep="\t", index=False)
    # PSD numerical check on the largest core sequence of every supported
    # high-census direction.
    high_keys = set(zip(hc["mask"], hc["species"]))
    high_dirs = directions[directions.apply(
        lambda r: (r["mask"], r["species"]) in high_keys, axis=1)
        & (directions["spatial_status"] == "ok")].copy()
    psd_rows = []
    for _, r in high_dirs.iterrows():
        pc = _psd_check_largest_sequence(r["window_file"], PRIMARY_LAG_MAX)
        psd_rows.append(dict(mask=r["mask"], species=r["species"],
                             pair_id=r["pair_id"], window_file=r["window_file"],
                             n_bins_largest=pc["n_bins_largest"],
                             n_sequences=pc["n_sequences"],
                             psd_min_eigen=pc["psd_min_eigen"],
                             psd_pass=pc["psd_pass"]))
    psd_df = pd.DataFrame(psd_rows)
    psd_df.to_csv(OUT / "stage1_spatial_psd_checks.tsv", sep="\t", index=False)
    # Complete-case covariate audit after species precision is known.
    cur_prec = species[species["mask"] == "current_paf_matched"][["species", "precision_status"]]
    audit = audit.merge(cur_prec, on="species", how="left")
    for c in ["aligned", "ratio_core", "ts_core", "n_win", "f_core", "f_fringe", "f_junk"]:
        audit[f"current_{c}_matches_summary"] = np.isclose(
            audit[f"current_{c}"], pd.to_numeric(cur_map.loc[audit["species"], c].to_numpy(),
                                                errors="coerce"),
            equal_nan=True, rtol=0, atol=1e-15)
    mass_map = gc.set_index("species")["mass_g"]
    audit["complete_case_precision_ok"] = (
        (audit["precision_status"] == "ok")
        & np.isfinite(pd.to_numeric(audit["current_aligned"], errors="coerce"))
        & np.isfinite(pd.to_numeric(audit["current_ratio_core"], errors="coerce"))
        & np.isfinite(pd.to_numeric(audit["current_ts_core"], errors="coerce"))
        & np.isfinite(pd.to_numeric(mass_map.loc[audit["species"]].to_numpy(), errors="coerce")))
    audit.to_csv(OUT / "stage1_current_covariate_audit.tsv", sep="\t", index=False)
    # 4. Measurement variance, null calibration, clade, covariate, precision scaling.
    combo = pd.concat([g.assign(mask="legacy_primary"), gc.assign(mask="current_paf_matched")], ignore_index=True)
    measure = _measurement_variance(combo, species, conc)
    measure.to_csv(OUT / "stage1_measurement_variance.tsv", sep="\t", index=False)
    indiv_sens = _individual_variance_sensitivity(measure)
    indiv_sens.to_csv(OUT / "stage1_individual_variance_sensitivity.tsv", sep="\t", index=False)
    null = _null_concentration(g, gc)
    null.to_csv(OUT / "stage1_null_concentration.tsv", sep="\t", index=False)
    clade_matched = _clade_matched_null(g, gc)
    clade_matched.to_csv(OUT / "stage1_clade_matched_null.tsv", sep="\t", index=False)
    source_sens = _source_sensitivity(g, gc)
    source_sens.to_csv(OUT / "stage1_source_sensitivity.tsv", sep="\t", index=False)
    interval_sens, census_intervals = _interval_sensitivity(g, gc)
    interval_sens.to_csv(OUT / "stage1_interval_sensitivity.tsv", sep="\t", index=False)
    required_comp = _required_compensation(null, clade_matched, source_sens)
    required_comp.to_csv(OUT / "stage1_required_compensation.tsv", sep="\t", index=False)
    geneal_sens = _genealogical_sensitivity(hc, measure)
    geneal_sens.to_csv(OUT / "stage1_genealogical_sensitivity.tsv", sep="\t", index=False)
    comp_bounds = _compensation_bounds(g, gc)
    comp_bounds.to_csv(OUT / "stage1_compensation_bounds.tsv", sep="\t", index=False)
    clade = _clade_sensitivity(g, gc)
    clade.to_csv(OUT / "stage1_clade_sensitivity.tsv", sep="\t", index=False)
    covar = _covariate_sensitivity(g, gc)
    covar.to_csv(OUT / "stage1_covariate_sensitivity.tsv", sep="\t", index=False)
    discrim = _discrimination_criteria(g, gc, hc, clade_matched, source_sens,
                                       interval_sens, comp_bounds, geneal_sens,
                                       covar, qc, upper_edge)
    discrim.to_csv(OUT / "stage1_discrimination_criteria.tsv", sep="\t", index=False)
    pscale = _precision_scaling(g, gc, species)
    pscale.to_csv(OUT / "stage1_precision_scaling.tsv", sep="\t", index=False)
    # 5. Phylogenetic PGLS and high-census PIC sensitivity.
    phylo_in, phylo_sens_path, phylo_pic_path = _phylogeny_input_and_run(g, gc)
    phylo_sens = pd.read_csv(phylo_sens_path, sep="\t")
    phylo_pic = pd.read_csv(phylo_pic_path, sep="\t")
    rejection = _rejection_scope(null, hc)
    rejection.to_csv(OUT / "stage1_rejection_scope.tsv", sep="\t", index=False)
    # 6. Validation summary.
    ok_dir = directions[directions["spatial_status"] == "ok"]
    cov_complete = audit[audit["complete_case_precision_ok"]]
    cov_diff_complete = int(cov_complete["diff_any"].sum())
    cov_current_ok = bool(all(
        audit[f"current_{c}_matches_summary"].all()
        for c in ["aligned", "ratio_core", "ts_core", "n_win", "f_core", "f_fringe", "f_junk"]))
    psd_checked = int(len(psd_df))
    psd_min_eig = float(psd_df["psd_min_eigen"].min()) if psd_checked else np.nan
    psd_pass = bool(psd_checked > 0 and psd_df["psd_pass"].all())
    lag_checks = {}
    for L in LAG_RANGES:
        vals = high_dirs[f"deff_L{L}"].dropna()
        bvals = high_dirs[f"b_eff_L{L}"].dropna()
        vvals = high_dirs[f"var_hac_L{L}"].dropna()
        lag_checks[f"min_deff_L{L}"] = float(vals.min()) if len(vals) else np.nan
        lag_checks[f"max_deff_L{L}"] = float(vals.max()) if len(vals) else np.nan
        lag_checks[f"min_b_eff_L{L}"] = float(bvals.min()) if len(bvals) else np.nan
        lag_checks[f"min_var_hac_L{L}"] = float(vvals.min()) if len(vvals) else np.nan
    lag_ok = bool(
        all(np.isfinite(lag_checks[f"min_deff_L{L}"]) and
            lag_checks[f"min_deff_L{L}"] > 0 and
            lag_checks[f"min_b_eff_L{L}"] > 0 and
            lag_checks[f"min_var_hac_L{L}"] >= 0
            for L in LAG_RANGES) and
        len(high_dirs) > 0 and
        np.all(high_dirs[[f"deff_L{L}" for L in LAG_RANGES]].notna().all(axis=1)))
    multi_pair_n = int((species["n_pairs"] > 1).sum())
    phylo_high_n = int(phylo_sens.loc[phylo_sens["model"] == "logPi ~ logNc", "n_high"].min()) if len(phylo_sens) else 0
    phylo_pic_n = int(phylo_pic["n_high_taxa"].min()) if len(phylo_pic) else 0
    phylo_sens_resid_types = set(phylo_sens.get("resid_type", pd.Series(dtype=str)))
    phylo_pic_methods = set(phylo_pic.get("pic_method", pd.Series(dtype=str)))
    phylo_pic_slopes = [float(v) for v in phylo_pic.get("pic_slope_logNc", pd.Series(dtype=float))]
    # Independently verify PIC slope/residual SD from exported contrasts; no sign requirement.
    pic_numeric_ok = False
    try:
        con = pd.read_csv(OUT / "stage1_phylogeny_high_contrasts.tsv", sep="\t")
        pic_numeric_ok = len(phylo_pic) == 2 and len(con) > 0
        for _, pr in phylo_pic.iterrows():
            sub = con[con["mask"] == pr["mask"]]
            px = sub["px"].to_numpy(float); py = sub["py"].to_numpy(float)
            if len(px) < 2 or np.sum(px * px) <= 0:
                pic_numeric_ok = False; break
            slope = float(np.sum(px * py) / np.sum(px * px))
            resid = py - slope * px
            if (abs(slope - float(pr["pic_slope_logNc"])) > 1e-10 or
                abs(float(np.std(resid, ddof=1)) - float(pr["pic_resid_sd"])) > 1e-10):
                pic_numeric_ok = False; break
    except Exception:
        pic_numeric_ok = False
    phylo_ok = bool(len(phylo_sens) >= 4 and len(phylo_pic) >= 2 and
                    phylo_high_n == 9 and phylo_pic_n == 9 and
                    phylo_sens_resid_types == {"response"} and
                    any("named" in str(x).lower() for x in phylo_pic_methods) and
                    phylo_sens[["low_resid_sd", "high_resid_sd"]].notna().all().all() and
                    phylo_pic[["pic_slope_logNc", "pic_resid_sd"]].notna().all().all() and
                    len(phylo_pic_slopes) > 0 and pic_numeric_ok)
    null_boot_cols = {"residual_bootstrap_trend", "var_ratio_residual_ci_low_trend_fixed",
                      "var_ratio_residual_ci_high_trend_fixed"}
    null_boot_ok = _null_bootstrap_valid(null)
    cov_model = covar[covar["model"] == "logNc+logMass+clade"]
    cov_diag_ok = bool(
        len(cov_model) == 2 and
        cov_model[["high_resid_n_negative", "high_resid_n"]].notna().all().all() and
        cov_model["high_resid_census_r2"].notna().all().all() and
        (cov_model["high_resid_n_negative"] >= 0).all() and
        (cov_model["high_resid_n_negative"] <= cov_model["high_resid_n"]).all())
    sup_dir = directions[directions["spatial_status"] == "ok"]
    mask_reest_ok = bool(
        len(sup_dir) > 0 and
        sup_dir["mask_reest_relative_se"].notna().all() and
        (sup_dir["mask_reest_relative_se"] >= 0).all() and
        (sup_dir["fixed_block_jackknife_relative_se"] > 0).all())
    def scomber_val(mask, col):
        q = sup_dir[(sup_dir["mask"] == mask) &
                    sup_dir["species"].str.startswith("Scomber scombrus")][col]
        return float(q.iloc[0]) if len(q) else np.nan
    scomber_mask = {
        "legacy_fixed_relative_jackknife_se": scomber_val("legacy_primary", "fixed_block_jackknife_relative_se"),
        "legacy_mask_reestimated_relative_jackknife_se": scomber_val("legacy_primary", "mask_reest_relative_se"),
        "current_fixed_relative_jackknife_se": scomber_val("current_paf_matched", "fixed_block_jackknife_relative_se"),
        "current_mask_reestimated_relative_jackknife_se": scomber_val("current_paf_matched", "mask_reest_relative_se")}
    clade_unw = clade_matched[clade_matched["comparator"] == "clade_matched_Birds_Fish"]
    clade_rew = clade_matched[clade_matched["comparator"] == "clade_proportion_reweighted"]
    clade_matched_ok = bool(
        len(clade_matched) == 4 and len(clade_unw) == 2 and len(clade_rew) == 2 and
        clade_matched["n_low"].gt(0).all() and
        clade_matched["p_le_empirical_trend"].between(0, 1).all() and
        clade_matched[["low_resid_sd", "high_resid_sd", "required_sigma_alpha05"]].notna().all().all() and
        clade_unw["low_clade_counts"].notna().all() and
        clade_unw["high_clade_counts"].notna().all())
    # exact clade composition qualification
    def _count_json(srow):
        return json.loads(srow)
    comp_counts_ok = False
    high_counts_ok = False
    for _, rr in clade_unw.iterrows():
        lc = _count_json(rr["low_clade_counts"])
        hc_counts = _count_json(rr["high_clade_counts"])
        if lc.get("Birds") == 54 and lc.get("Fish") == 9:
            comp_counts_ok = True
        if hc_counts.get("Birds") == 2 and hc_counts.get("Fish") == 7:
            high_counts_ok = True
    # interval coverage qualification
    interval_coverage_ok = bool(
        "n_high_1e9_with_interval" in interval_sens.columns and
        interval_sens["n_high_1e9_with_interval"].notna().all() and
        (interval_sens["n_high_1e9_with_interval"] >= 0).all() and
        (interval_sens["n_high_1e9_with_interval"] <= interval_sens["n_high_1e9"]).all() and
        interval_sens["high_1e9_interval_coverage"].notna().all() and
        interval_sens["high_1e9_interval_coverage"].between(0, 1).all())
    src_match = source_sens[source_sens["analysis"] == "lower_matched_high_source_groups"]
    source_ok = bool(
        len(src_match) == 2 and
        src_match["p_le_empirical_trend"].between(0, 1).all() and
        source_sens["p_le_empirical_trend"].dropna().between(0, 1).all() and
        {"lower_matched_high_source_groups", "leave_one_high_source_group_out_lower",
         "leave_one_lower_source_group_out"}.issubset(set(source_sens["analysis"])))
    interval_ok = bool(
        len(interval_sens) == 6 and
        (interval_sens["n_intervals"] == 89).all() and
        interval_sens["n_intervals_matched"].gt(0).all() and
        interval_sens[["high1e9_log10_sd", "all_lower_p_le_empirical_trend",
                        "clade_matched_p_le_empirical_trend"]].notna().all().all())
    comp_ok = bool(
        len(required_comp) >= 6 and
        required_comp[["missing_log10_variance", "required_additional_log10_sd",
                       "multiplicative_factor"]].notna().all().all() and
        (required_comp["missing_log10_variance"] >= 0).all())
    prov_path = OUT / "stage1_protocol_provenance.json"
    prov = json.loads(prov_path.read_text()) if prov_path.exists() else {}
    provenance_ok = bool(
        "v6_timeline_from_auditor" in prov and
        "v7_freeze_time_utc" in prov and "v8_freeze_time_utc" in prov and
        "v9_freeze_time_utc" in prov and "v10_freeze_time_utc" in prov and
        "v11_freeze_time_utc" in prov and "v12_freeze_time_utc" in prov and
        "v13_freeze_time_utc" in prov and "v14_freeze_time_utc" in prov and
        "post-inspection" in str(prov.get("v6_status", "")).lower() and
        "prospectively" in str(prov.get("v7_status", "")).lower() and
        "prospectively" in str(prov.get("v8_status", "")).lower() and
        "prospectively" in str(prov.get("v9_status", "")).lower() and
        "not prospectively" in str(prov.get("v10_status", "")).lower() and
        "prospectively" in str(prov.get("v11_status", "")).lower() and
        "prospectively" in str(prov.get("v12_status", "")).lower() and
        "prospectively" in str(prov.get("v13_status", "")).lower() and
        "prospectively" in str(prov.get("v14_status", "")).lower() and
        "prospectively" in str(prov.get("v15_status", "")).lower() and
        "prospectively" in str(prov.get("v16_status", "")).lower() and
        "prospectively" in str(prov.get("v17_status", "")).lower() and
        "prospectively" in str(prov.get("v18_status", "")).lower() and
        "prospectively" in str(prov.get("v19_status", "")).lower() and
        "not prospectively" in str(prov.get("v20_status", "")).lower() and
        "prospectively" in str(prov.get("v21_status", "")).lower())
    readme_text = (OUT / "README.md").read_text()
    reproduction_ok = bool(
        "VGP_LEGACY_WINDOWS" in readme_text and
        "VGP_CURRENT_WINDOWS" in readme_text and
        "Input staging" in readme_text and
        "Requirements" in readme_text and
        "1,045" in readme_text and "1,053" in readme_text and
        "stage1_required_windows.tsv" in readme_text)
    geneal_ok = bool(
        len(geneal_sens) > 0 and
        {"group_phi_scenario", "group_effective_units_scenario",
         "high_species_phi_scenario", "high_species_effective_units_scenario"}.issubset(set(geneal_sens["row_type"])) and
        geneal_sens["phi_break_even"].notna().all() and
        geneal_sens["g_break_even"].notna().all() and
        geneal_sens["technical_fraction"].notna().all() and
        geneal_sens["note"].str.contains("not estimated true genealogical replication").all())
    comp_rows = comp_bounds[comp_bounds["scenario_type"] != "summary"].copy()
    comp_bounds_ok = bool(
        len(comp_bounds) > 0 and
        {"summary", "mutation_ancestry_covariance", "combined"}.issubset(set(comp_bounds["scenario_type"])) and
        {"all_lower_all_clades", "clade_matched_Birds_Fish",
         "clade_proportion_reweighted", "source_matched_high_groups"}.issubset(set(comp_bounds["comparator"])) and
        comp_rows["cov_required"].notna().all() and
        comp_rows["rho_required"].notna().all() and
        (comp_rows.apply(lambda r: bool(r["feasible"]) == (abs(float(r["rho_required"])) <= 1.0), axis=1)).all() and
        comp_bounds["note"].str.contains("model-relative").all() and
        {"clade_matched_Birds_Fish", "clade_proportion_reweighted"}.issubset(set(required_comp["comparator"])))
    discrim_ok = bool(
        len(discrim) >= 7 and
        {"finite_range_compression_vs_extrapolation", "linked_selection_interference",
         "mutation_rate_life_history_compensation", "reproductive_skew_demography",
         "repair_linked_gBGC", "individual_representativeness",
         "genealogical_replication"}.issubset(set(discrim["hypothesis"])) and
        {"executable_test", "computed_statistic", "threshold_or_requirement",
         "passes_criterion", "test_status", "decision"}.issubset(set(discrim.columns)) and
        discrim["computed_statistic"].notna().all() and
        discrim["decision"].notna().all())
    compression_orientation_ok = bool(
        _compression_persistence_criterion([0.0001, 0.0001], [0.0001, 0.0001],
                                           [0.6, 0.6], [0.0, 0.0]) and
        not _compression_persistence_criterion([0.9999, 0.0001], [0.0001, 0.0001],
                                               [0.6, 0.6], [0.0, 0.0]))
    individual_criterion_ok = bool(
        not _individual_replication_criterion({"sp1": {"i1"}}, 2) and
        _individual_replication_criterion({"sp1": {"i1", "i2"}}, 2) and
        not _individual_replication_criterion({"sp1": {"i1", "i2"}, "sp2": {"i1"}}, 2) and
        not _individual_replication_criterion({"sp1": []}, 2))
    val = dict(
        n_primary_legacy=len(g), n_primary_current=len(gc),
        n_species_rows=len(species),
        n_species_mapped=int((species["mapping_status"] == "mapped").sum()),
        n_species_precision_ok=int((species["precision_status"] == "ok").sum()),
        n_species_precision_partial=int((species["precision_status"] == "partial_spatial_support").sum()),
        n_species_precision_any=int(species["precision_status"].isin(["ok", "partial_spatial_support"]).sum()),
        precision_status_counts=species["precision_status"].value_counts().to_dict(),
        direction_rows=len(directions),
        direction_spatial_ok=int(len(ok_dir)),
        pair_rows=len(pairs),
        multi_pair_species_rows=multi_pair_n,
        multi_pair_unique_species=int(species.loc[species["n_pairs"] > 1, "species"].nunique()),
        max_reconstructed_pi_abs_error=float(species["reconstructed_abs_error"].max(skipna=True)),
        max_core_sum_consistency_error=float(directions["core_sum_consistency_error"].max(skipna=True)),
        max_block_jackknife_error=float(directions["block_jackknife_error"].max(skipna=True)),
        min_core_pair_count=int(directions["min_pair_count"].min()),
        no_core_window_directions=int((directions["spatial_status"] == "no_core_windows").sum()),
        insufficient_spatial_support_directions=int((directions["spatial_status"] == "insufficient_spatial_support").sum()),
        max_b_eff_bound_error=float(np.max(directions.loc[directions["b_eff"].notna(), "b_eff"] -
                                           directions.loc[directions["b_eff"].notna(), "n_core_windows_used"])) if directions["b_eff"].notna().any() else np.nan,
        precision_scaling_rows=len(pscale),
        high_census_rows=len(hc),
        high_census_precision_ok=int((hc["precision_status"] == "ok").sum()),
        high_census_precision_partial=int((hc["precision_status"] == "partial_spatial_support").sum()),
        high_census_precision_any=int(hc["precision_status"].isin(["ok", "partial_spatial_support"]).sum()),
        high_census_precision_fail=int((~hc["precision_status"].isin(["ok", "partial_spatial_support"])).sum()),
        high_census_deff_min=float(hc["deff_min"].min(skipna=True)),
        high_census_deff_median=float(hc["deff_mean"].median(skipna=True)),
        high_census_b_eff_min_median=float(hc["b_eff_min"].median(skipna=True)),
        finite_b_eff=bool(np.all(species.loc[species["precision_status"].isin(["ok", "partial_spatial_support"]), "b_eff_min"] > 0)),
        concentration_rows=len(conc),
        measurement_rows=len(measure),
        measurement_includes_open_ended=bool(len(measure) == len(conc)),
        null_rows=len(null),
        clade_rows=len(clade),
        covariate_rows=len(covar),
        current_covariate_audit_rows=len(audit),
        current_covariate_complete_cases=int(len(cov_complete)),
        current_covariate_complete_cases_differing_from_legacy=cov_diff_complete,
        current_covariate_all_match_current_summary=cov_current_ok,
        psd_high_census_checked=psd_checked,
        psd_high_census_min_eigen=psd_min_eig,
        psd_high_census_pass=psd_pass,
        high_census_lag_sensitivity=lag_checks,
        phylogeny_sensitivity_rows=len(phylo_sens),
        phylogeny_pic_rows=len(phylo_pic),
        phylogeny_high_taxa_matched=phylo_high_n,
        phylogeny_pic_high_taxa=phylo_pic_n,
        phylogeny_resid_types=sorted(str(x) for x in phylo_sens_resid_types),
        phylogeny_pic_methods=sorted(str(x) for x in phylo_pic_methods),
        phylogeny_pic_slopes=phylo_pic_slopes,
        null_residual_bootstrap_trend_refit=null_boot_ok,
        covariate_high_resid_all_negative=bool(len(cov_model) > 0 and
            (cov_model["high_resid_n_negative"] == cov_model["high_resid_n"]).all()),
        covariate_high_resid_census_r2_min=float(cov_model["high_resid_census_r2"].min()) if len(cov_model) else np.nan,
        covariate_high_resid_means=[float(v) for v in cov_model["high_resid_mean"]] if len(cov_model) else [],
        mask_reest_supported_rows=int(len(sup_dir)),
        mask_reest_high_census_supported=int(len(high_dirs)),
        scomber_mask_reest=scomber_mask,
        clade_matched_null_rows=len(clade_matched),
        clade_matched_null_p=[float(v) for v in clade_matched["p_le_empirical_trend"]],
        source_sensitivity_rows=len(source_sens),
        source_matched_p=[float(v) for v in src_match["p_le_empirical_trend"]],
        interval_sensitivity_rows=len(interval_sens),
        census_interval_count=int(len(census_intervals)),
        required_compensation_rows=len(required_comp),
        required_compensation_factors=[float(v) for v in required_comp["multiplicative_factor"]],
        genealogical_sensitivity_rows=len(geneal_sens),
        genealogical_phi_break_even={f"{r['mask']}|{r['threshold']:g}": float(r['phi_break_even'])
                                      for _, r in geneal_sens[geneal_sens["row_type"] == "group_phi_scenario"]
                                      .drop_duplicates(["mask", "threshold"]).iterrows()},
        genealogical_g_break_even={f"{r['mask']}|{r['threshold']:g}": float(r['g_break_even'])
                                    for _, r in geneal_sens[geneal_sens["row_type"] == "group_effective_units_scenario"]
                                    .drop_duplicates(["mask", "threshold"]).iterrows()},
        compression_orientation_test=compression_orientation_ok,
        individual_criterion_test=individual_criterion_ok,
        compensation_bounds_rows=len(comp_bounds),
        discrimination_criteria_rows=len(discrim),
        clade_reweighted_p=[float(v) for v in clade_rew["p_le_empirical_trend"]],
        high_census_interval_coverage=[float(v) for v in interval_sens["high_1e9_interval_coverage"].unique()],
        forecast_evidence_rows=len(forecast_ev),
        individual_variance_rows=len(indiv_sens),
        upper_edge_rows=len(upper_edge),
        upper_edge_supported=_upper_edge_supported(upper_edge),
        upper_edge_supported_by_mask=({str(r["mask"]): bool(r["passes_criterion"])
                                      for _, r in upper_edge.iterrows()}
                                     if _upper_edge_mask_support_valid(upper_edge) else {}),
        upper_edge_support_consistency=_upper_edge_consistency(upper_edge),
        upper_edge_power_rows=len(upper_power),
        block_deletion_cohort_rows=len(block_cohorts),
        census_neutral_null_rows=len(census_null),
        manifest_required_files=int(len(existing_manifest)),
        manifest_precheck_missing=int(sum(len(v) for v in missing_req.values())),
        forecast_10e7_total_median_legacy=int(forecast_ev[(forecast_ev["holdout_group"]=="nc_ge_1e7")&(forecast_ev["mask"]=="legacy_primary")&(forecast_ev["census_threshold"]==1e9)&(forecast_ev["component"]=="pi_total")].n_exceed.iloc[0]) if len(forecast_ev) else None,
        rejection_scope_rows=len(rejection),
    )
    val["passes"] = dict(
        mapped_all=bool(val["n_species_mapped"] == len(species)),
        core_primary_match=bool(np.isfinite(val["max_reconstructed_pi_abs_error"]) and
                                val["max_reconstructed_pi_abs_error"] <= 1e-10),
        core_sum=bool(np.isfinite(val["max_core_sum_consistency_error"]) and
                      val["max_core_sum_consistency_error"] <= 1e-12),
        jackknife=bool(np.isfinite(val["max_block_jackknife_error"]) and
                       val["max_block_jackknife_error"] <= 1e-12),
        spatial_support_high_census=bool(val["high_census_precision_any"] == len(hc) and val["high_census_rows"] > 0),
        spatial_full_support_high_census=bool(val["high_census_precision_ok"] > 0),
        spatial_psd=bool(val["psd_high_census_pass"]),
        lag_range_sensitivity=bool(lag_ok),
        measurement_complete=bool(val["measurement_includes_open_ended"] and val["measurement_rows"] > 0),
        null_valid=bool(len(null) > 0 and null["p_le_empirical_trend"].dropna().between(0, 1).all()),
        null_residual_bootstrap_trend_refit=bool(null_boot_ok),
        effective_count_bound=bool(np.isfinite(val["max_b_eff_bound_error"]) and
                                   val["max_b_eff_bound_error"] <= 1e-12 and
                                   not np.any(directions.loc[directions["spatial_status"] != "ok", "b_eff"].notna())),
        clade_covariate_complete=bool(len(clade) > 0 and len(covar) > 0),
        covariate_interpretation_diagnostics=bool(cov_diag_ok),
        current_covariates=bool(cov_current_ok and val["current_covariate_audit_rows"] > 0 and
                                val["current_covariate_complete_cases"] > 0 and
                                val["current_covariate_complete_cases_differing_from_legacy"] > 0),
        multi_pair_components=bool(len(pairs) > 0 and multi_pair_n > 0),
        phylogeny_complete=bool(phylo_ok),
        mask_reestimation=bool(mask_reest_ok),
        clade_matched_null=bool(clade_matched_ok and comp_counts_ok and high_counts_ok),
        census_source_sensitivity=bool(source_ok),
        census_interval_sensitivity=bool(interval_ok and interval_coverage_ok),
        required_compensation=bool(comp_ok),
        genealogical_sensitivity=bool(geneal_ok),
        compensation_bounds=bool(comp_bounds_ok),
        discrimination_criteria=bool(discrim_ok and compression_orientation_ok and individual_criterion_ok),
        compression_orientation_test=bool(compression_orientation_ok),
        individual_criterion_test=bool(individual_criterion_ok),
        protocol_provenance=bool(provenance_ok),
        reproduction_instructions=bool(reproduction_ok),
        precision_scaling_complete=bool(len(pscale) > 0 and "n" in pscale.columns),
        forecast_evidence=bool(len(forecast_ev) == 16 and (forecast_ev["n_high"] > 0).all()),
        individual_variance_sensitivity=bool(len(indiv_sens)==32 and
                                              (indiv_sens.loc[indiv_sens["feasible_scenario"], "latent_species_sd"]>=0).all() and
                                              indiv_sens.loc[~indiv_sens["feasible_scenario"], "latent_species_sd"].isna().all()),
        census_neutral_null=bool(len(census_null) > 0 and
                                  (lambda c: len(c) > 0 and
                                   c[["census_nc","pi_total","predicted_pi_four_allele",
                                      "required_mu_four_allele"]].notna().all().all() and
                                   (c["required_mu_four_allele"] > 0).all() and
                                   census_null_summary[["n"]].notna().all().all() and
                                   len(census_null_summary) >= 4)(census_null[census_null["mutation_calibration_available"]])),
        block_deletion_cohorts=bool(len(block_cohorts) == 4 and
                                    (block_cohorts["n_species"] > 0).all() and
                                    block_cohorts["max_relative_block_deletion"].notna().all()),
        upper_edge_sensitivity=bool(_upper_edge_mask_support_valid(upper_edge) and
                                    _upper_edge_consistency(upper_edge) and
                                    upper_edge[["upper_edge_shortfall","lower_tail_elevation","range_ratio",
                                                "calibrated_p_value","calibrated_null_T_q95",
                                                "validation_false_support_rate"]].notna().all().all() and
                                    len(upper_power) > 0),
    )
    (OUT / "stage1_validation.json").write_text(json.dumps(val, indent=2))
    print(json.dumps(val, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
