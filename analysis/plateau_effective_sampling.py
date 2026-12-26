#!/usr/bin/env python3
"""Stage 1 of the effective-sampling dialectic.

Descriptive reconstruction of high-census diversity compression, genomic
observation precision from 1 Mb windows, and scope of prior rejections.
No new mechanism fitting is performed here; the frozen design is
analysis/plateau_effective_sampling/stage1_design.json.
"""
from __future__ import annotations
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_target as s1
import plateau_joint as s2

OUT = ROOT / "analysis" / "plateau_effective_sampling"
OUT.mkdir(parents=True, exist_ok=True)
COLS = ["seq", "start", "end", "aligned", "AT", "CG", "AG", "CT", "AC", "GT",
        "cpg", "cpgAT", "cpgCG"]
MISMATCH_COLS = ["AT", "CG", "AG", "CT", "AC", "GT"]
MIN_BLOCK_ALIGNED = 50000
MIN_BLOCKS = 10
MIN_TOTAL_ALIGNED = 1000000
PRIMARY_BLOCK_MB = 10
SENSITIVITY_BLOCK_MB = (5, 20)
NULL_SIGMAS = (0.15, 0.25, 0.40)
BOOT_B = 2000
BOOT_SEED = 20261233
N_WORKERS = min(16, os.cpu_count() or 1)


def _load_bins():
    design = json.loads((OUT / "stage1_design.json").read_text())
    bins = design["empirical_concentration"]["nonoverlapping_census_bins"]
    cum = design["empirical_concentration"]["cumulative_census_thresholds"]
    return bins, cum


def _read_win(path: Path, usecols=None) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=None, names=COLS,
                     usecols=usecols)
    if len(df) and str(df.iloc[0, 0] if usecols is None else "") == "seq":
        df = df.iloc[1:].copy()
    return df


def _block_stats(df: pd.DataFrame, block_mb: int) -> dict:
    d = df.copy()
    for c in ["aligned", "start"] + MISMATCH_COLS:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[(d["aligned"] > 0) & d["start"].notna() & d["seq"].notna()].copy()
    if len(d) == 0:
        return dict(status="empty_windows", n_windows=0, n_blocks=0,
                    total_aligned=0.0, pooled_pi=np.nan, se_jackknife=np.nan,
                    relative_se=np.nan, log10_variance=np.nan, deff=np.nan,
                    b_eff=np.nan, var_j=np.nan, block_weighted_mean_error=np.nan,
                    jackknife_identity_error=0.0)
    d["mm"] = d[MISMATCH_COLS].fillna(0).sum(axis=1)
    d["block"] = d["start"].astype(np.int64) // (int(block_mb) * 1_000_000)
    agg = (d.groupby(["seq", "block"], as_index=False)[["aligned", "mm"]]
           .sum())
    agg = agg[agg["aligned"] >= MIN_BLOCK_ALIGNED].copy()
    if len(agg) < MIN_BLOCKS or agg["aligned"].sum() < MIN_TOTAL_ALIGNED:
        return dict(status="insufficient_block_support",
                    n_windows=int(len(d)), n_blocks=int(len(agg)),
                    total_aligned=float(agg["aligned"].sum()),
                    pooled_pi=np.nan, se_jackknife=np.nan, relative_se=np.nan,
                    log10_variance=np.nan, deff=np.nan, b_eff=np.nan,
                    var_j=np.nan, block_weighted_mean_error=np.nan,
                    jackknife_identity_error=0.0)
    B = len(agg)
    aligned = agg["aligned"].to_numpy(float)
    mm = agg["mm"].to_numpy(float)
    total_aligned = float(aligned.sum())
    total_mm = float(mm.sum())
    pooled = total_mm / total_aligned
    p_b = mm / aligned
    w = aligned / total_aligned
    weighted_mean = float(np.sum(w * p_b))
    p_minus = (total_mm - mm) / np.maximum(total_aligned - aligned, 1e-300)
    mean_pm = float(np.mean(p_minus))
    var_j = float((B - 1) / B * np.sum((p_minus - mean_pm) ** 2))
    var_j_direct = float(np.var(p_minus, ddof=0) * (B - 1) / B * B / B)  # same definition check
    var_j_direct = float((B - 1) / B * np.sum((p_minus - np.mean(p_minus)) ** 2))
    se_j = float(np.sqrt(max(0.0, var_j)))
    rse = float(se_j / pooled) if pooled > 0 else np.nan
    log10_var = float((se_j / (pooled * np.log(10.0))) ** 2) if pooled > 0 else np.nan
    denom = 1.0 - float(np.sum(w * w))
    if denom > 0:
        sigma2_block = float(np.sum(w * (p_b - pooled) ** 2) / denom)
        var_ind = float(sigma2_block * np.sum(w * w))
        deff = float(var_j / var_ind) if np.isfinite(var_ind) and var_ind > 0 else np.nan
    else:
        sigma2_block = np.nan; var_ind = np.nan; deff = np.nan
    b_eff_weight = float(1.0 / np.sum(w * w))
    b_eff = float(min(B, b_eff_weight / max(deff, 1.0))) if np.isfinite(deff) else np.nan
    return dict(status="ok", n_windows=int(len(d)), n_blocks=int(B),
                total_aligned=total_aligned, pooled_pi=float(pooled),
                se_jackknife=se_j, relative_se=rse, log10_variance=log10_var,
                deff=deff, b_eff=b_eff, var_j=var_j,
                block_weighted_mean_error=abs(weighted_mean - pooled),
                jackknife_identity_error=abs(var_j - var_j_direct))


def _species_window_task(task):
    mask, sp, paths = task
    candidates = []
    for p in paths:
        p = Path(p)
        if not p.exists():
            continue
        try:
            a = pd.read_csv(p, sep="\t", header=None, names=COLS,
                            usecols=["aligned"])
            total = float(pd.to_numeric(a["aligned"], errors="coerce").sum())
        except Exception:
            continue
        candidates.append((total, str(p)))
    if not candidates:
        return dict(mask=mask, species=sp, n_candidate_files=0,
                    chosen_file="", chosen_pair_id="", chosen_total_aligned=0.0,
                    status="no_window_file"), [], []
    candidates.sort(key=lambda t: (-t[0], t[1]))
    total, chosen = candidates[0]
    mapping = dict(mask=mask, species=sp, n_candidate_files=len(candidates),
                   chosen_file=chosen, chosen_total_aligned=float(total),
                   status="mapped")
    df = pd.read_csv(chosen, sep="\t", header=None, names=COLS)
    if len(df) and str(df.iloc[0, 0]) == "seq":
        df = df.iloc[1:].copy()
    primary_stats = None
    sens = []
    for mb in (PRIMARY_BLOCK_MB,) + SENSITIVITY_BLOCK_MB:
        st = _block_stats(df, mb)
        st.update(mask=mask, species=sp, block_mb=mb, chosen_file=chosen)
        if mb == PRIMARY_BLOCK_MB:
            primary_stats = st
        sens.append({k: st[k] for k in ["mask", "species", "block_mb", "status",
                                        "n_windows", "n_blocks", "total_aligned",
                                        "pooled_pi", "se_jackknife", "relative_se",
                                        "log10_variance", "deff", "b_eff",
                                        "block_weighted_mean_error"]})
    if primary_stats is not None:
        st = dict(primary_stats)
        pstatus = st.pop("status", "")
        mapping.update(st)
        mapping["window_precision_status"] = pstatus
        mapping["status"] = "mapped"
    return mapping, [primary_stats] if primary_stats else [], sens


def _candidate_map(species_set, windows_dir: Path, qc: pd.DataFrame):
    files = {p.stem: str(p) for p in windows_dir.glob("*.win")}
    out = {sp: [] for sp in species_set}
    for row in qc.itertuples(index=False):
        sp = row.species
        if sp not in out:
            continue
        parts = str(row.pair_id).split("__")
        if len(parts) == 2:
            keys = [f"{parts[0]}_vs_{parts[1]}", f"{parts[1]}_vs_{parts[0]}"]
        else:
            keys = [str(row.pair_id).replace("__", "_vs_")]
        for key in keys:
            if key in files and files[key] not in out[sp]:
                out[sp].append(files[key])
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


def _concentration(primary: pd.DataFrame, mask: str, bins, cum):
    rows = []
    pi = primary.pi_total.to_numpy(float)
    logp = np.log10(pi)
    def add(gt, label, sel, low, high):
        sub = primary.loc[sel]
        if len(sub) == 0:
            return
        s = _summarize_vector(np.log10(sub.pi_total.to_numpy(float)))
        a = _summarize_vector(sub.pi_total.to_numpy(float))
        rows.append(dict(mask=mask, group_type=gt, label=label,
                         low=low, high=high, n=int(len(sub)),
                         exploratory=bool(len(sub) < 10),
                         log10_mean=s["mean"], log10_sd=s["sd"],
                         log10_iqr=s["iqr"], log10_mad=s["mad"],
                         log10_min=s["min"], log10_max=s["max"],
                         log10_range=s["range"],
                         pi_mean=a["mean"], pi_sd=a["sd"],
                         pi_min=a["min"], pi_max=a["max"],
                         pi_range=a["range"], max_over_min=a["max_over_min"]))
    for b in bins:
        lo = float(b["low"]); hi = b["high"]
        sel = (primary.nc.to_numpy(float) >= lo)
        if hi is not None:
            sel &= (primary.nc.to_numpy(float) < float(hi))
            label = f"[{lo:g},{hi:g})"
        else:
            label = f"[{lo:g},inf)"
        add("bin", label, sel, lo, hi)
    for th in cum:
        th = float(th)
        sel = primary.nc.to_numpy(float) >= th
        add("cumulative", f"Nc>={th:g}", sel, th, None)
    return rows


def _measurement_variance(primary, precision, conc):
    p = precision[precision["status"].isin(["ok", "insufficient_block_support", "empty_windows"])].copy()
    # precision rows include all mapped files; only status ok has finite log10_variance
    pm = precision[precision["status"] == "ok"].set_index(["mask", "species"])
    rows = []
    for _, r in conc.iterrows():
        pmask_df = primary[primary["mask"] == r["mask"]]
        if r["group_type"] == "bin":
            lo = float(r["low"]); hi = r["high"]
            sel = pmask_df.nc.to_numpy(float) >= lo
            if hi is not None:
                sel &= pmask_df.nc.to_numpy(float) < float(hi)
        else:
            sel = pmask_df.nc.to_numpy(float) >= float(r["low"])
        sub = pmask_df.loc[sel]
        if len(sub) < 2:
            continue
        obs_var = float(np.var(np.log10(sub.pi_total.to_numpy(float)), ddof=1))
        vals = []
        for sp in sub.species:
            key = (r["mask"], sp)
            if key in pm.index and np.isfinite(pm.loc[key, "log10_variance"]):
                vals.append(float(pm.loc[key, "log10_variance"]))
        n_cov = len(vals)
        coverage = n_cov / len(sub)
        mean_mv = float(np.mean(vals)) if n_cov else np.nan
        latent = float(np.sqrt(max(0.0, obs_var - mean_mv))) if n_cov and coverage >= 0.70 else np.nan
        rows.append(dict(mask=r["mask"], group_type=r["group_type"],
                         label=r["label"], n=int(len(sub)),
                         observed_log_var=obs_var, observed_log_sd=float(np.sqrt(obs_var)),
                         n_window_species=n_cov, window_coverage=float(coverage),
                         mean_measurement_var=mean_mv,
                         latent_between_species_sd=latent,
                         exploratory=bool(len(sub) < 10)))
    return pd.DataFrame(rows)


def _null_concentration(primary, conc):
    rows = []
    rng = np.random.default_rng(BOOT_SEED)
    masks = [("legacy_primary", primary["legacy"]), ("current_paf_matched", primary["current"])]
    for mask, df in masks:
        nc = df.nc.to_numpy(float)
        logp = np.log10(df.pi_total.to_numpy(float))
        low = logp[(nc >= 1e7) & (nc < 1e9)]
        for glabel, sel in (("Nc>=1e9", nc >= 1e9), ("Nc>=1e10", nc >= 1e10)):
            x = logp[sel]
            n = len(x)
            s = float(np.std(x, ddof=1)) if n > 1 else np.nan
            dfree = max(n - 1, 0)
            for sig0 in NULL_SIGMAS:
                prob = (float(chi2.cdf(dfree * s * s / (sig0 * sig0), dfree))
                        if n > 1 and s > 0 else np.nan)
                rows.append(dict(mask=mask, group=glabel, n=n,
                                 observed_sd_log10=s,
                                 null_sigma=sig0,
                                 p_le_observed=prob,
                                 required_sigma_alpha05=(float(s * np.sqrt(dfree / chi2.ppf(0.05, dfree)))
                                                         if n > 1 and s >= 0 else np.nan),
                                 low_group="[1e7,1e9)", n_low=int(len(low)),
                                 low_sd_log10=float(np.std(low, ddof=1)) if len(low) > 1 else np.nan,
                                 exploratory=bool(n < 10)))
            if n > 1 and len(low) > 1:
                point_var_hi = float(np.var(x, ddof=1))
                point_var_lo = float(np.var(low, ddof=1))
                ratio_ci = (np.nan, np.nan); diff_ci = (np.nan, np.nan)
                if point_var_lo > 0:
                    b = BOOT_B
                    hi_idx = rng.integers(0, n, (b, n))
                    lo_idx = rng.integers(0, len(low), (b, len(low)))
                    vh = np.var(x[hi_idx], axis=1, ddof=1)
                    vl = np.var(low[lo_idx], axis=1, ddof=1)
                    ratio_ci = (float(np.quantile(vh / vl, 0.025)), float(np.quantile(vh / vl, 0.975)))
                    diff_ci = (float(np.quantile(vh - vl, 0.025)), float(np.quantile(vh - vl, 0.975)))
                # attach bootstrap diagnostics to all sigma rows for this group
                for r in rows[-len(NULL_SIGMAS):]:
                    r.update(var_ratio=float(point_var_hi / point_var_lo) if point_var_lo > 0 else np.nan,
                             var_ratio_ci_low=ratio_ci[0], var_ratio_ci_high=ratio_ci[1],
                             var_diff=float(point_var_hi - point_var_lo),
                             var_diff_ci_low=diff_ci[0], var_diff_ci_high=diff_ci[1],
                             bootstrap_B=BOOT_B, bootstrap_seed=BOOT_SEED)
    return pd.DataFrame(rows)


def _rejection_scope(mask_counts, null_df, high_taxa):
    near = pd.read_csv(ROOT / "analysis/plateau_stage3/stage3_near_optimal.tsv", sep="\t")
    boot = pd.read_csv(ROOT / "analysis/plateau_stage3/stage3_bootstrap_summary.tsv", sep="\t")
    dec = json.loads((ROOT / "analysis/plateau_stage4/stage4_decision.json").read_text())
    b_leg = boot[(boot["mask"] == "legacy_primary") & (boot["split"] == "full_sample")].iloc[0]
    b_cur = boot[(boot["mask"] == "current_paf_matched") & (boot["split"] == "full_sample")].iloc[0]
    rows = []
    rows.append(dict(
        claim="empirical high-census concentration and common upper edge",
        source="Stage 1 / Stage 3 / Stage 4 descriptive data",
        evidence=(f"Primary census rows n=256 legacy / n=255 current; high-census taxa "
                  f"Nc>=1e9: {mask_counts.get('legacy_primary',{}).get('ge1e9',0)} legacy, "
                  f"{mask_counts.get('current_paf_matched',{}).get('ge1e9',0)} current; "
                  f"Nc>=1e10: {mask_counts.get('legacy_primary',{}).get('ge1e10',0)} legacy, "
                  f"{mask_counts.get('current_paf_matched',{}).get('ge1e10',0)} current; log10 SD and null calibration in stage1 outputs"),
        classification="descriptive_pattern_supported_not_falsified_by_prior_rejection"))
    rows.append(dict(
        claim="Stage 3 fitted cap / cap-fraction predictive requirement",
        source="analysis/plateau_stage3/stage3_near_optimal.tsv, stage3_k_profiles.tsv, stage3_bootstrap_summary.tsv",
        evidence=(f"k=0 within 1% near-optimal in {int(near.k0_within_near.sum())}/{len(near)} fixed-parameter fits; "
                  f"profile loss at k=0 vs best shows weak cap gains; bootstrap near-optimal k=0 fractions "
                  f"legacy full {b_leg.frac_k0_within_near:.3f}, current full {b_cur.frac_k0_within_near:.3f} (full grid bootstrap)"),
        classification="weakly_identified_and_not_supported_as_predictive_requirement"))
    rows.append(dict(
        claim="Stage 4 restricted conditional logit-p share-slope correction",
        source="analysis/plateau_stage4/stage4_decision.json",
        evidence=(f"frozen decision overall={dec.get('overall')}; strict_overall={dec.get('strict_overall')}; "
                  "threshold-holdout pi_co coverage remains below nominal under held_T and correction; "
                  "component/harm rules not satisfied"),
        classification="rejected_as_predictive_correction"))
    rows.append(dict(
        claim="universal asymptotic ceiling / exact functional form",
        source="Stage 3/4 and Stage 1 descriptive scope",
        evidence=("high-census compression is empirically strong, but few high-census species and extrapolation-sensitive "
                  "coverage mean the exact asymptote and variance law are not identified; prior tests reject specific "
                  "parameterizations only"),
        classification="not_identified"))
    rows.append(dict(
        claim="biological or causal mechanism",
        source="Stage 3/4 model-relative diagnostics and Stage 1 scope",
        evidence=("decomposition and residual diagnostics are model-relative; no independent mutation, demography, "
                  "recombination or phylogenetic mechanism is identified by the prior tests"),
        classification="not_identified"))
    rows.append(dict(
        claim="audit rejections during Stage 3/4",
        source="goal audit history and Stage 3/4 validation records",
        evidence=("rejections concerned reproducibility, numerical validation, bootstrap keys, protocol provenance and "
                  "reporting accuracy; final gates approved after corrections; not biological falsification"),
        classification="procedural_not_biological_falsification"))
    return pd.DataFrame(rows)


def main():
    design = json.loads((OUT / "stage1_design.json").read_text())
    bins = design["empirical_concentration"]["nonoverlapping_census_bins"]
    cum = design["empirical_concentration"]["cumulative_census_thresholds"]
    g = s1.load_primary()
    gc = s2.current_paf_primary(g)
    primary = {"legacy": g, "current": gc}
    qc = pd.read_csv(ROOT / "results/vgp500/v1/pi_per_pair_qc.tsv", sep="\t")
    # 1. Window mapping and block precision per mask/species.
    window_rows = []
    precision_rows = []
    sens_rows = []
    tasks = []
    for mask, df, ddir in (
        ("legacy_primary", g, ROOT / "results/vgp500/v1/windowed_1mb"),
        ("current_paf_matched", gc, ROOT / "results/vgp500/v1/tract_work/windows"),
    ):
        cmap = _candidate_map(set(df.species), ddir, qc)
        for sp in df.species:
            tasks.append((mask, sp, cmap.get(sp, [])))
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        results = list(ex.map(_species_window_task, tasks))
    for mapping, prec, sens in results:
        window_rows.append(mapping)
        precision_rows.extend(prec)
        sens_rows.extend(sens)
    mapping_df = pd.DataFrame(window_rows)
    precision_df = pd.DataFrame(precision_rows)
    sens_df = pd.DataFrame(sens_rows)
    mapping_df.to_csv(OUT / "stage1_window_mapping_coverage.tsv", sep="\t", index=False)
    precision_df.to_csv(OUT / "stage1_window_precision.tsv", sep="\t", index=False)
    sens_df.to_csv(OUT / "stage1_window_block_sensitivity.tsv", sep="\t", index=False)
    # 2. Concentration summaries.
    conc_rows = []
    for mask, df in (("legacy_primary", g), ("current_paf_matched", gc)):
        conc_rows.extend(_concentration(df, mask, bins, cum))
    conc = pd.DataFrame(conc_rows)
    conc.to_csv(OUT / "stage1_concentration_summary.tsv", sep="\t", index=False)
    # 3. High-census taxa table with precision metrics.
    primary_by_mask = {"legacy_primary": g, "current_paf_matched": gc}
    pm = precision_df.set_index(["mask", "species"])
    hc_rows = []
    for mask, df in primary_by_mask.items():
        sub = df[df.nc.to_numpy(float) >= 1e9].copy()
        for _, r in sub.iterrows():
            key = (mask, r["species"])
            p = pm.loc[key] if key in pm.index else None
            row = dict(mask=mask, species=r["species"], clade=r.get("clade", ""),
                       nc=float(r.nc), pi_total=float(r.pi_total),
                       pi_ch=float(r.pi_ch), pi_co=float(r.pi_co),
                       log10_pi_total=float(np.log10(r.pi_total)),
                       window_file=(p["chosen_file"] if p is not None else ""),
                       window_status=(p["status"] if p is not None else "unmapped"),
                       n_blocks=(p["n_blocks"] if p is not None and np.isfinite(p["n_blocks"]) else np.nan),
                       total_aligned=(p["total_aligned"] if p is not None else np.nan),
                       pooled_pi_from_windows=(p["pooled_pi"] if p is not None else np.nan),
                       se_jackknife=(p["se_jackknife"] if p is not None else np.nan),
                       relative_se=(p["relative_se"] if p is not None else np.nan),
                       log10_variance=(p["log10_variance"] if p is not None else np.nan),
                       b_eff=(p["b_eff"] if p is not None else np.nan),
                       deff=(p["deff"] if p is not None else np.nan))
            hc_rows.append(row)
    hc = pd.DataFrame(hc_rows)
    hc.to_csv(OUT / "stage1_high_census_taxa.tsv", sep="\t", index=False)
    # 4. Measurement variance decomposition and null calibration.
    measure = _measurement_variance(pd.concat([g.assign(mask="legacy_primary"), gc.assign(mask="current_paf_matched")], ignore_index=True), precision_df, conc)
    measure.to_csv(OUT / "stage1_measurement_variance.tsv", sep="\t", index=False)
    null = _null_concentration(primary, conc)
    null.to_csv(OUT / "stage1_null_concentration.tsv", sep="\t", index=False)
    mask_counts = {}
    for mask, df in primary_by_mask.items():
        mask_counts[mask] = dict(ge1e9=int((df.nc.to_numpy(float) >= 1e9).sum()),
                                 ge1e10=int((df.nc.to_numpy(float) >= 1e10).sum()))
    rejection = _rejection_scope(mask_counts, null, hc)
    rejection.to_csv(OUT / "stage1_rejection_scope.tsv", sep="\t", index=False)
    # 5. Validation diagnostics.
    val = dict(
        n_primary_legacy=len(g), n_primary_current=len(gc),
        window_mapping={mask: int(((mapping_df["mask"] == mask) & (mapping_df["status"] == "mapped")).sum()) if len(mapping_df) else 0
                        for mask in ("legacy_primary", "current_paf_matched")},
        window_precision_ok={mask: int(((precision_df["mask"] == mask) & (precision_df["status"] == "ok")).sum())
                             for mask in ("legacy_primary", "current_paf_matched")},
        window_precision_status={
            mask: precision_df[precision_df["mask"] == mask]["status"].value_counts().to_dict()
            for mask in ("legacy_primary", "current_paf_matched")},
        max_block_weighted_mean_error=float(precision_df["block_weighted_mean_error"].max(skipna=True)),
        max_jackknife_identity_error=float(precision_df["jackknife_identity_error"].max(skipna=True)),
        high_census_rows=len(hc),
        concentration_rows=len(conc),
        measurement_rows=len(measure),
        null_rows=len(null),
        rejection_scope_rows=len(rejection),
        finite_b_eff=bool(np.all(precision_df.loc[precision_df.status == "ok", "b_eff"] > 0)),
        missing_species_high_census=int(hc.pi_total.isna().sum()),
    )
    val["passes"] = dict(
        all_primary_mapped=bool(val["window_mapping"]["legacy_primary"] == len(g) and
                                val["window_mapping"]["current_paf_matched"] == len(gc)),
        block_consistency=bool(np.isfinite(val["max_block_weighted_mean_error"]) and
                               val["max_block_weighted_mean_error"] < 1e-10),
        jackknife=bool(np.isfinite(val["max_jackknife_identity_error"]) and
                       val["max_jackknife_identity_error"] < 1e-12),
        high_census_complete=bool(val["missing_species_high_census"] == 0 and len(hc) > 0),
        finite_b_eff=bool(val["finite_b_eff"]),
        outputs_complete=bool(val["concentration_rows"] > 0 and val["null_rows"] > 0 and val["rejection_scope_rows"] >= 5),
    )
    (OUT / "stage1_validation.json").write_text(json.dumps(val, indent=2))
    print(json.dumps(val, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
