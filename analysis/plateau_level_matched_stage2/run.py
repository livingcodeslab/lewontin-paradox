#!/usr/bin/env python3
"""Stage 2 level-matched generative analysis (frozen protocol stage2_design.json)."""
from __future__ import annotations
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "analysis"))
import plateau_target as s1  # noqa: E402
import plateau_effective_sampling as s1e  # noqa: E402

Design = json.loads((OUT / "stage2_design.json").read_text())
BETA_GRID = tuple(float(x) for x in Design["model"]["beta_grid"])
SIGMA_FIXED = tuple(float(x) for x in Design["model"]["sigma_grid"]["fixed_values"])
SIGMA_MULT = tuple(float(x) for x in Design["model"]["sigma_grid"]["multipliers_of_sigma_ref"])
B_MAIN = int(Design["simulation"]["B_main"])
B_VAL = int(Design["simulation"]["B_validation"])
SEED_MAIN = int(Design["simulation"]["seed_main"])
SEED_VAL = int(Design["simulation"]["seed_validation"])
CORE_STATS = tuple(Design["compatibility_decision_rules"]["core_statistics"])


def load_inputs():
    g = s1.load_primary()
    gc, _, _ = s1e._corrected_current_primary(g)
    frames = {"legacy_primary": g, "current_paf_matched": gc}
    cal = pd.read_csv(ROOT / "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv", sep="\t")
    mut = cal[cal["parameter"] == "mutation_per_generation"].copy()
    mu_by_clade = {str(r["clade"]): float(r["value"]) for _, r in mut.iterrows()}
    muts = pd.read_csv(ROOT / "analysis/plateau_effective_sampling/stage1_neutral_mutation_species.tsv", sep="\t")
    for cl in ("Birds", "Fish"):
        v = muts.loc[muts["clade"] == cl, "mutation_rate_per_bp_generation"].astype(float).to_numpy()
        geo = float(10.0 ** np.mean(np.log10(v)))
        sd = float(np.std(np.log10(v), ddof=1))
        if abs(geo - mu_by_clade[cl]) > 1e-17:
            raise ValueError(f"mutation calibration mismatch {cl}")
    win = pd.read_csv(ROOT / "analysis/plateau_effective_sampling/stage1_window_precision.tsv", sep="\t")
    obs_map = {}
    for _, r in win.iterrows():
        obs_map[(str(r["mask"]), str(r["species"]))] = (float(r["log10_var_total"])
                                                        if np.isfinite(float(r["log10_var_total"])) else 0.0,
                                                        str(r.get("precision_status", "")),
                                                        float(r.get("relative_se_total", np.nan)))
    inter = pd.read_csv(ROOT / "analysis/plateau_target/census_intervals.tsv", sep="\t")
    inter_map = {str(r["species"]).strip(): (float(r["low"]), float(r["high"]))
                 for _, r in inter.iterrows()}
    # Transform and attach mutation / observation metadata to every primary row.
    out = {}
    for mask, df in frames.items():
        d = df.copy()
        d["H"] = pd.to_numeric(d["pi_total"], errors="coerce")
        d["nc"] = pd.to_numeric(d["nc"], errors="coerce")
        ok = (d["H"] > 0) & (d["H"] < 0.75) & (d["nc"] > 0) & d["clade"].isin(["Birds", "Fish"])
        d["transform_valid"] = ok
        d["theta"] = np.where(ok, d["H"] / (1.0 - 4.0 * d["H"] / 3.0), np.nan)
        d["Y"] = np.where(ok, np.log10(d["theta"] / 4.0), np.nan)
        d["X"] = np.where(ok, np.log10(d["nc"]), np.nan)
        d["mu_clade"] = d["clade"].map(mu_by_clade)
        d["log10_mu_clade"] = np.log10(d["mu_clade"])
        d["Y_adj"] = d["Y"] - d["log10_mu_clade"]
        d["obs_var"] = 0.0
        d["obs_precision_status"] = ""
        d["obs_relative_se"] = np.nan
        d["has_obs_proxy"] = False
        d["has_census_interval"] = False
        d["census_interval_low"] = np.nan
        d["census_interval_high"] = np.nan
        for i, sp in enumerate(d["species"].astype(str)):
            ov, ps, rse = obs_map.get((mask, sp), (0.0, "", np.nan))
            d.iloc[i, d.columns.get_loc("obs_var")] = ov
            d.iloc[i, d.columns.get_loc("obs_precision_status")] = ps
            d.iloc[i, d.columns.get_loc("obs_relative_se")] = rse
            d.iloc[i, d.columns.get_loc("has_obs_proxy")] = bool((mask, sp) in obs_map and np.isfinite(ov) and ov > 0)
            if sp in inter_map:
                lo, hi = inter_map[sp]
                d.iloc[i, d.columns.get_loc("has_census_interval")] = bool(np.isfinite(lo) and np.isfinite(hi))
                d.iloc[i, d.columns.get_loc("census_interval_low")] = lo
                d.iloc[i, d.columns.get_loc("census_interval_high")] = hi
        out[mask] = d.reset_index(drop=True)
    # X0: median over high-primary species; same species/census in both masks.
    hb = out["legacy_primary"].loc[out["legacy_primary"]["nc"] >= 1e9, ["species", "X"]].drop_duplicates("species")
    hc = out["current_paf_matched"].loc[out["current_paf_matched"]["nc"] >= 1e9, ["species", "X"]].drop_duplicates("species")
    hb = hb.sort_values("species"); hc = hc.sort_values("species")
    if list(hb["species"]) != list(hc["species"]) or not np.allclose(hb["X"], hc["X"]):
        raise ValueError("high-primary species/census mismatch across masks")
    X0 = float(np.median(hb["X"].to_numpy(float)))
    for d in out.values():
        d["X_minus_X0"] = d["X"] - X0
        d["high_1e9"] = d["nc"] >= 1e9
        d["high_1e10"] = d["nc"] >= 1e10
        d["lower_reference"] = (d["clade"].isin(["Birds", "Fish"]) &
                                (d["nc"] >= 1e7) & (d["nc"] < 1e9) & d["transform_valid"])
    return out, mu_by_clade, muts, X0, inter_map


def mutation_scenarios(mu_by_clade, muts):
    def sd(cl):
        v = muts.loc[muts["clade"] == cl, "mutation_rate_per_bp_generation"].astype(float).to_numpy()
        return float(np.std(np.log10(v), ddof=1))
    def n(cl):
        return int((muts["clade"] == cl).sum())
    sb, sf = sd("Birds"), sd("Fish")
    nb, nf = n("Birds"), n("Fish")
    rows = [
        dict(name="baseline", shift_bird=0.0, shift_fish=0.0),
        dict(name="bird_plus_fish_minus_1se", shift_bird=+sb / math.sqrt(nb), shift_fish=-sf / math.sqrt(nf)),
        dict(name="bird_minus_fish_plus_1se", shift_bird=-sb / math.sqrt(nb), shift_fish=+sf / math.sqrt(nf)),
        dict(name="bird_plus_1sd", shift_bird=+sb, shift_fish=0.0),
        dict(name="fish_plus_1sd", shift_bird=0.0, shift_fish=+sf),
        dict(name="bird_minus_1sd", shift_bird=-sb, shift_fish=0.0),
        dict(name="fish_minus_1sd", shift_bird=0.0, shift_fish=-sf),
    ]
    return rows


def reference_scatter(frames):
    lr = {}
    for mask, d in frames.items():
        s = d[d["lower_reference"]].copy()
        s = s[["species", "X", "Y_adj"]].sort_values("species")
        lr[mask] = s
    m = lr["legacy_primary"].merge(lr["current_paf_matched"], on="species", suffixes=("_leg", "_cur"))
    if len(m) == 0:
        raise ValueError("no paired lower-reference species")
    x = 0.5 * (m["X_leg"] + m["X_cur"])
    y = 0.5 * (m["Y_adj_leg"] + m["Y_adj_cur"])
    gamma, c = np.polyfit(x, y, 1)
    resid = y - (c + gamma * x)
    sigma_ref = float(np.sqrt(np.sum(resid ** 2) / (len(y) - 2)))
    r_leg = m["Y_adj_leg"].to_numpy(float) - (c + gamma * m["X_leg"].to_numpy(float))
    r_cur = m["Y_adj_cur"].to_numpy(float) - (c + gamma * m["X_cur"].to_numpy(float))
    rho = float(np.corrcoef(r_leg, r_cur)[0, 1]) if len(m) > 2 else 0.0
    if not np.isfinite(rho):
        rho = 0.0
    rho = float(np.clip(rho, 0.0, 1.0))
    return dict(n_paired_species=int(len(m)), lower_ref_legacy=int(len(lr["legacy_primary"])),
                lower_ref_current=int(len(lr["current_paf_matched"])),
                pooled_slope=float(gamma), pooled_intercept=float(c), sigma_ref=sigma_ref,
                sigma_ref_legacy=float(np.sqrt(np.sum(r_leg ** 2) / (len(r_leg) - 2))),
                sigma_ref_current=float(np.sqrt(np.sum(r_cur ** 2) / (len(r_cur) - 2))),
                rho_mask=rho, fit_species="Birds and Fish, 1e7<=Nc<1e9, paired masks averaged per species",
                assumptions="lower-census residual scatter reference; no high-census scatter used; OLS free slope nuisance; no measurement-error subtraction")


def sigma_grid(sigma_ref):
    rows = []
    for v in SIGMA_FIXED:
        rows.append(dict(sigma=float(v), source="fixed_grid", is_primary=False))
    rows.append(dict(sigma=float(sigma_ref), source="sigma_ref_pooled_lower_birds_fish", is_primary=True))
    for k in SIGMA_MULT:
        rows.append(dict(sigma=float(k * sigma_ref), source=f"sigma_ref_x{k:g}", is_primary=False))
    # deduplicate by rounded sigma; keep primary flag if any source primary
    out = {}
    for r in rows:
        key = round(float(r["sigma"]), 12)
        if key not in out:
            out[key] = r
        elif r["is_primary"]:
            out[key] = r
    return [out[k] for k in sorted(out)]


def ols_stats(y, x, beta, x0):
    x = np.asarray(x, float); y = np.asarray(y, float)
    n = len(y)
    xb = x.mean(); yb = y.mean()
    sxx = float(np.sum((x - xb) ** 2))
    slope = float(np.sum((x - xb) * (y - yb)) / sxx) if sxx > 0 else np.nan
    intercept = yb - slope * xb
    resid = y - (intercept + slope * x)
    sse = float(np.sum(resid ** 2))
    se = float(np.sqrt(sse / max(n - 2, 1) / sxx)) if sxx > 0 and n > 2 else np.nan
    r2 = float(1.0 - sse / np.sum((y - yb) ** 2)) if np.sum((y - yb) ** 2) > 0 else np.nan
    a_beta = float(np.mean(y - beta * (x - x0)))
    r_beta = y - (a_beta + beta * (x - x0))
    return dict(slope=slope, slope_se=se, intercept=intercept, r2=r2, a_beta=a_beta,
                residual_sd=float(np.std(r_beta, ddof=1)) if n > 1 else np.nan)


def edge_stats(h, lower_h):
    h = np.asarray(h, float); lo = np.asarray(lower_h, float)
    shift = float(np.mean(h) - np.mean(lo))
    upper_ref = float(np.max(lo) + shift)
    lower_ref = float(np.min(lo) + shift)
    shortfall = float(1.0 - np.max(h) / upper_ref) if upper_ref > 0 else np.nan
    elevation = float(np.min(h) / lower_ref - 1.0) if lower_ref > 0 else np.nan
    edge = float(min(shortfall, elevation)) if np.isfinite(shortfall) and np.isfinite(elevation) else np.nan
    rng = float(upper_ref - lower_ref)
    range_ratio = float((np.max(h) - np.min(h)) / rng) if rng > 0 else np.nan
    return dict(shortfall=shortfall, elevation=elevation, upper_edge_T=edge, range_ratio=range_ratio,
                upper_reference=upper_ref, lower_reference=lower_ref)


def collect_observed_subset(d, mut_shift, beta_values, x0):
    # d is a high-subset frame for one mask/threshold; mutation shift applies by clade.
    H = d["H"].to_numpy(float)
    X = d["X"].to_numpy(float)
    logmu = d["log10_mu_clade"].to_numpy(float)
    if "shift_bird" in mut_shift:
        sh = np.where(d["clade"].astype(str).to_numpy() == "Birds", mut_shift["shift_bird"],
                      mut_shift["shift_fish"])
        logmu = logmu + sh
    Y = d["Y"].to_numpy(float)
    Y_adj = Y - logmu
    out = {}
    for b in beta_values:
        st = ols_stats(Y_adj, X, float(b), x0)
        out[float(b)] = st
    return dict(H=H, X=X, Y_adj=Y_adj, logmu=logmu, by_beta=out)


def observed_table(frames, lower_ref_h, mut_scenarios, x0, sigma_ref, sigma_rows, rho_mask):
    rows = []
    cols = ["mask", "threshold", "species", "clade", "nc", "X", "X_minus_X0", "H", "Y", "Y_adj",
            "log10_mu_clade", "theta", "obs_var", "has_obs_proxy", "has_census_interval",
            "census_interval_low", "census_interval_high"]
    for mask, d in frames.items():
        for th, name, flag in [(1e9, "Nc>=1e9", "high_1e9"), (1e10, "Nc>=1e10", "high_1e10")]:
            sub = d[d[flag]].sort_values("species").reset_index(drop=True)
            base = json.loads(json.dumps([r for r in mut_scenarios if r["name"] == "baseline"][0]))
            obs = collect_observed_subset(sub, base, BETA_GRID, x0)
            lower_h = lower_ref_h[mask]
            H = obs["H"]; Y_adj = obs["Y_adj"]; X = obs["X"]
            ed = edge_stats(H, lower_h)
            log10_H = np.log10(H)
            for b in BETA_GRID:
                st = obs["by_beta"][float(b)]
                rows.append(dict(
                    mask=mask, threshold=name, beta=float(b),
                    slope_ols=st["slope"], slope_se=st["slope_se"], intercept=st["intercept"], r2=st["r2"],
                    a_beta=st["a_beta"], residual_sd_beta=st["residual_sd"],
                    mean_H=float(np.mean(H)), median_H=float(np.median(H)),
                    max_H=float(np.max(H)), min_H=float(np.min(H)),
                    mean_log10_H=float(np.mean(log10_H)),
                    mean_Y_adj=float(np.mean(Y_adj)), median_Y_adj=float(np.median(Y_adj)),
                    std_Y_adj=float(np.std(Y_adj, ddof=1)),
                    mean_log10_mu_clade=float(np.mean(sub["log10_mu_clade"])),
                    median_log10_mu_clade=float(np.median(sub["log10_mu_clade"])),
                    X_mean=float(np.mean(X)), X_min=float(np.min(X)), X_max=float(np.max(X)),
                    log10_H_sd=float(np.std(log10_H, ddof=1)),
                    absolute_H_sd=float(np.std(H, ddof=1)),
                    log10_H_range=float(np.max(log10_H) - np.min(log10_H)),
                    residual_sd_to_sigma_ref=float(st["residual_sd"] / sigma_ref),
                    log10_H_sd_to_sigma_ref=float(np.std(log10_H, ddof=1) / sigma_ref),
                    absolute_H_sd_to_sigma_ref=float(np.std(H, ddof=1) / sigma_ref),
                    shortfall=ed["shortfall"], elevation=ed["elevation"],
                    upper_edge_T=ed["upper_edge_T"], range_ratio=ed["range_ratio"],
                    upper_reference=ed["upper_reference"], lower_reference=ed["lower_reference"],
                    sigma_ref=sigma_ref, rho_mask=rho_mask,
                    note="observed shared-location high-census statistics; transformed-level summary and residual/reference ratios; baseline mutation calibration"))
    return pd.DataFrame(rows)


def observed_rows_for_sim(sub, lower_h, x0, beta, mut_scenario):
    obs = collect_observed_subset(sub, mut_scenario, [beta], x0)
    H = obs["H"]; X = obs["X"]; Y_adj = obs["Y_adj"]
    st = obs["by_beta"][float(beta)]
    ed = edge_stats(H, lower_h)
    return dict(
        slope=st["slope"], slope_se=st["slope_se"], r2=st["r2"],
        residual_sd_beta=st["residual_sd"], a_beta=st["a_beta"],
        mean_H=float(np.mean(H)), median_H=float(np.median(H)),
        max_H=float(np.max(H)), min_H=float(np.min(H)),
        log10_H_sd=float(np.std(np.log10(H), ddof=1)),
        absolute_H_sd=float(np.std(H, ddof=1)),
        log10_H_range=float(np.max(np.log10(H)) - np.min(np.log10(H))),
        shortfall=ed["shortfall"], elevation=ed["elevation"],
        upper_edge_T=ed["upper_edge_T"], range_ratio=ed["range_ratio"])


def _quantile_stats(sim, obs, B):
    sim = np.asarray(sim, float); obs = float(obs); n = len(sim)
    q025, q50, q975 = np.nanquantile(sim, [0.025, 0.5, 0.975])
    lo = (1.0 + np.sum(sim <= obs)) / (n + 1.0)
    hi = (1.0 + np.sum(sim >= obs)) / (n + 1.0)
    tail = min(lo, hi)
    p2 = float(min(1.0, 2.0 * tail))
    mcse_tail = float(np.sqrt(max(tail * (1.0 - tail), 0.0) / (n + 1.0)))
    def _q_mcse(p):
        # order-statistic density estimate using a +/-0.0125 quantile window
        p_lo = max(0.001, p - 0.0125); p_hi = min(0.999, p + 0.0125)
        ql, qh = np.nanquantile(sim, [p_lo, p_hi])
        if not (np.isfinite(ql) and np.isfinite(qh)) or qh <= ql:
            return np.nan
        dens = (p_hi - p_lo) / (qh - ql)
        if not np.isfinite(dens) or dens <= 0:
            return np.nan
        return float(np.sqrt(p * (1.0 - p) / (n + 1.0)) / dens)
    return dict(q025=float(q025), q50=float(q50), q975=float(q975),
                q025_mcse=_q_mcse(0.025), q975_mcse=_q_mcse(0.975),
                p_low=float(lo), p_high=float(hi), p_two=p2,
                inside95=bool(q025 <= obs <= q975),
                mcse_p_low=float(np.sqrt(max(lo * (1.0 - lo), 0.0) / (n + 1.0))),
                mcse_p_high=float(np.sqrt(max(hi * (1.0 - hi), 0.0) / (n + 1.0))),
                mcse_p_two=float(min(1.0, 2.0 * mcse_tail)),
                mcse_p_two_derivation="delta-method on 2*min(tail); capped at 1; tail SE from binomial (n+1)")

def _paired_noise(b, n, sigma, obs_leg, obs_cur, rho, rng):
    if n == 0:
        return np.zeros((b, 0)), np.zeros((b, 0))
    zc = rng.standard_normal((b, n))
    zl = rng.standard_normal((b, n))
    zcur = rng.standard_normal((b, n))
    s = max(0.0, float(sigma))
    r = min(1.0, max(0.0, float(rho)))
    el = s * (math.sqrt(r) * zc + math.sqrt(1.0 - r) * zl)
    ec = s * (math.sqrt(r) * zc + math.sqrt(1.0 - r) * zcur)
    if np.any(np.asarray(obs_leg) > 0):
        el = el + rng.standard_normal((b, n)) * np.sqrt(np.asarray(obs_leg, float))[None, :]
    if np.any(np.asarray(obs_cur) > 0):
        ec = ec + rng.standard_normal((b, n)) * np.sqrt(np.asarray(obs_cur, float))[None, :]
    el = el - el.mean(axis=1, keepdims=True)
    ec = ec - ec.mean(axis=1, keepdims=True)
    return el, ec



def run_model_simulation(frames, obs_df, X0, sigma_ref, sigma_rows, muts, mut_by_clade, rho_mask):
    """Paired-mask simulation preserving nested five-species subset within nine-species draws."""
    compat_rows = []
    sim_store = {}
    lower_h = {mask: frames[mask].loc[frames[mask]["lower_reference"], "H"].to_numpy(float)
               for mask in frames}
    # Fixed full nine-species ordering (same species in both masks).
    full_species = frames["legacy_primary"].loc[frames["legacy_primary"]["high_1e9"], "species"].sort_values().tolist()
    nested_species = frames["legacy_primary"].loc[frames["legacy_primary"]["high_1e10"], "species"].sort_values().tolist()
    nested_idx = np.array([full_species.index(sp) for sp in nested_species], dtype=int)
    threshold_specs = [(1e9, "Nc>=1e9", None), (1e10, "Nc>=1e10", nested_idx)]
    for th, th_name, idx in threshold_specs:
        # no separate RNG here: full nine-species draws are generated once per sigma/obs below
        pass
    for si, sr in enumerate(sigma_rows):
        sigma = float(sr["sigma"])
        for oi, obs_mode in enumerate(("zero", "stage1_proxy")):
            # generate full nine-species paired noise once; nested uses slices of these same draws
            full_frames = {}
            for mask in ("legacy_primary", "current_paf_matched"):
                full_frames[mask] = frames[mask][frames[mask]["high_1e9"]].sort_values("species").reset_index(drop=True)
            assert list(full_frames["legacy_primary"]["species"]) == full_species
            assert list(full_frames["current_paf_matched"]["species"]) == full_species
            obs_leg_full = full_frames["legacy_primary"]["obs_var"].to_numpy(float) if obs_mode == "stage1_proxy" else np.zeros(len(full_species))
            obs_cur_full = full_frames["current_paf_matched"]["obs_var"].to_numpy(float) if obs_mode == "stage1_proxy" else np.zeros(len(full_species))
            seed_scen = int(SEED_MAIN + 1000 * si + 10 * oi)
            rng = np.random.default_rng(seed_scen)
            eps_leg_full, eps_cur_full = _paired_noise(B_MAIN, len(full_species), sigma, obs_leg_full, obs_cur_full, rho_mask, rng)
            for th, th_name, idx in threshold_specs:
                use_idx = np.arange(len(full_species)) if idx is None else np.asarray(idx, dtype=int)
                species_sub = [full_species[i] for i in use_idx]
                subs = {mask: full_frames[mask].iloc[use_idx].reset_index(drop=True) for mask in full_frames}
                assert list(subs["legacy_primary"]["species"]) == species_sub
                assert list(subs["current_paf_matched"]["species"]) == species_sub
                X_by_mask = {m: subs[m]["X"].to_numpy(float) for m in subs}
                H_by_mask = {m: subs[m]["H"].to_numpy(float) for m in subs}
                logmu_by_mask = {m: subs[m]["log10_mu_clade"].to_numpy(float) for m in subs}
                clade_arr = subs["legacy_primary"]["clade"].astype(str).to_numpy()
                eps_full_by_mask = {"legacy_primary": eps_leg_full,
                                    "current_paf_matched": eps_cur_full}
                # derive nested eps from full draws, centering within subset for the shared location adjustment
                eps_by_mask = {}
                for mask in ("legacy_primary", "current_paf_matched"):
                    es = eps_full_by_mask[mask][:, use_idx]
                    es = es - es.mean(axis=1, keepdims=True)
                    eps_by_mask[mask] = es
                for mut in muts:
                    logmu = {}
                    y_adj_obs = {}
                    for mask in ("legacy_primary", "current_paf_matched"):
                        sh = np.where(clade_arr == "Birds", mut["shift_bird"], mut["shift_fish"])
                        lm = logmu_by_mask[mask] + sh
                        logmu[mask] = lm
                        y_adj_obs[mask] = subs[mask]["Y"].to_numpy(float) - lm
                    for beta in BETA_GRID:
                        for mask in ("legacy_primary", "current_paf_matched"):
                            eps = eps_by_mask[mask]
                            X = X_by_mask[mask]
                            Xc = X - X0
                            lm = logmu[mask]
                            a_b = float(np.mean(y_adj_obs[mask] - beta * Xc))
                            st_obs = ols_stats(y_adj_obs[mask], X, beta, X0)
                            Hobs = H_by_mask[mask]
                            edobs = edge_stats(Hobs, lower_h[mask])
                            obs_vec = dict(
                                slope_ols=st_obs["slope"], residual_sd_beta=st_obs["residual_sd"],
                                log10_H_sd=float(np.std(np.log10(Hobs), ddof=1)),
                                absolute_H_sd=float(np.std(Hobs, ddof=1)),
                                upper_edge_T=edobs["upper_edge_T"])
                            y_adj_sim = a_b + beta * Xc[None, :] + eps
                            Y_sim = y_adj_sim + lm[None, :]
                            theta_sim = 4.0 * np.power(10.0, Y_sim)
                            H_sim = theta_sim / (1.0 + (4.0 / 3.0) * theta_sim)
                            xb = X.mean(); sxx = float(np.sum((X - xb) ** 2))
                            slope_sim = beta + (eps @ (X - xb)) / sxx
                            resid_sd_sim = np.std(eps, axis=1, ddof=1)
                            logh = np.log10(H_sim)
                            log_sd_sim = np.std(logh, axis=1, ddof=1)
                            abs_sd_sim = np.std(H_sim, axis=1, ddof=1)
                            Hbar = np.mean(H_sim, axis=1)
                            lo = lower_h[mask]
                            shift = Hbar - np.mean(lo)
                            upper_ref = np.max(lo) + shift
                            lower_ref = np.min(lo) + shift
                            maxH = np.max(H_sim, axis=1); minH = np.min(H_sim, axis=1)
                            shortf = 1.0 - maxH / upper_ref
                            elev = minH / lower_ref - 1.0
                            Tedge = np.minimum(shortf, elev)
                            rrange = (maxH - minH) / (upper_ref - lower_ref)
                            stat_sim = {
                                "slope_ols": slope_sim,
                                "residual_sd_beta": resid_sd_sim,
                                "log10_H_sd": log_sd_sim,
                                "absolute_H_sd": abs_sd_sim,
                                "upper_edge_T": Tedge,
                            }
                            row = dict(
                                mask=mask, threshold=th_name, beta=float(beta),
                                sigma=float(sigma), sigma_source=sr["source"],
                                is_primary_sigma=bool(sr["is_primary"]),
                                mutation_scenario=mut["name"], obs_mode=obs_mode,
                                n_high=len(Hobs), B=B_MAIN, seed=seed_scen,
                                nested_subset_of="Nc>=1e9" if th == 1e10 else "",
                                observed_slope_ols=obs_vec["slope_ols"],
                                observed_residual_sd_beta=obs_vec["residual_sd_beta"],
                                observed_log10_H_sd=obs_vec["log10_H_sd"],
                                observed_absolute_H_sd=obs_vec["absolute_H_sd"],
                                observed_upper_edge_T=obs_vec["upper_edge_T"],
                                observed_mean_H=float(np.mean(Hobs)),
                                observed_median_H=float(np.median(Hobs)),
                                observed_max_H=float(np.max(Hobs)),
                                observed_min_H=float(np.min(Hobs)),
                                observed_log10_H_range=float(np.max(np.log10(Hobs)) - np.min(np.log10(Hobs))),
                                observed_shortfall=edobs["shortfall"],
                                observed_elevation=edobs["elevation"],
                                observed_range_ratio=edobs["range_ratio"],
                                observed_a_beta=a_b,
                                sim_mean_H_mean=float(np.mean(Hbar)),
                                sim_median_H_median=float(np.median(np.median(H_sim, axis=1))),
                                sim_max_H_q95=float(np.quantile(maxH, 0.95)),
                                sim_min_H_q05=float(np.quantile(minH, 0.05)),
                                sim_shortfall_q025=float(np.nanquantile(shortf, 0.025)),
                                sim_shortfall_q975=float(np.nanquantile(shortf, 0.975)),
                                sim_elevation_q025=float(np.nanquantile(elev, 0.025)),
                                sim_elevation_q975=float(np.nanquantile(elev, 0.975)),
                                sim_range_ratio_q025=float(np.nanquantile(rrange, 0.025)),
                                sim_range_ratio_q975=float(np.nanquantile(rrange, 0.975)),
                            )
                            inside = []
                            margins = []
                            margin_stats = []
                            for stat in CORE_STATS:
                                qs = _quantile_stats(stat_sim[stat], obs_vec[stat], B_MAIN)
                                row[f"obs_{stat}"] = obs_vec[stat]
                                for k, v in qs.items():
                                    row[f"sim_{stat}_{k}"] = v
                                inside.append(qs["inside95"])
                                lo_m = qs["q025_mcse"]; hi_m = qs["q975_mcse"]
                                obs_s = obs_vec[stat]
                                if obs_s < qs["q025"]:
                                    marg = (obs_s - qs["q025"]) / lo_m if (np.isfinite(lo_m) and lo_m > 0) else np.nan
                                elif obs_s > qs["q975"]:
                                    marg = (qs["q975"] - obs_s) / hi_m if (np.isfinite(hi_m) and hi_m > 0) else np.nan
                                else:
                                    m1 = (obs_s - qs["q025"]) / lo_m if (np.isfinite(lo_m) and lo_m > 0) else np.inf
                                    m2 = (qs["q975"] - obs_s) / hi_m if (np.isfinite(hi_m) and hi_m > 0) else np.inf
                                    marg = min(m1, m2)
                                margins.append(marg); margin_stats.append(stat)
                            row["joint_compatible"] = bool(all(inside))
                            row["max_marginal_mcse_p_two"] = float(max(row[f"sim_{s}_mcse_p_two"] for s in CORE_STATS))
                            if len(margins) and np.isfinite(margins).any():
                                j = int(np.nanargmin(margins))
                                row["min_interval_margin_endpoint_mcse"] = float(margins[j])
                                row["min_interval_margin_stat"] = margin_stats[j]
                            else:
                                row["min_interval_margin_endpoint_mcse"] = np.nan
                                row["min_interval_margin_stat"] = ""
                            compat_rows.append(row)
                            if sr["is_primary"] and mut["name"] == "baseline":
                                sim_store[(mask, th_name, float(beta), obs_mode)] = {
                                    stat: (float(row[f"sim_{stat}_q025"]), float(row[f"sim_{stat}_q975"]),
                                           row[f"sim_{stat}_inside95"]) for stat in CORE_STATS
                                }
    return pd.DataFrame(compat_rows), sim_store

def beta_scatter_region(compat, frames, X0):
    rows = []
    # X span high per mask/threshold
    xspan = {}
    for mask in ("legacy_primary", "current_paf_matched"):
        for th_name, flag in [("Nc>=1e9", "high_1e9"), ("Nc>=1e10", "high_1e10")]:
            X = frames[mask].loc[frames[mask][flag], "X"].to_numpy(float)
            xspan[(mask, th_name)] = float(np.max(X) - np.min(X))
    for keys, g in compat.groupby(["mask", "threshold", "mutation_scenario", "obs_mode", "sigma", "sigma_source", "is_primary_sigma"], sort=True):
        mask, th, mut, obs, sig, ssrc, isprim = keys
        comp = g[g["joint_compatible"]].sort_values("beta")
        bs = [float(x) for x in comp["beta"]]
        beta_upper = max(bs) if bs else np.nan
        beta_lower = min(bs) if bs else np.nan
        if np.isfinite(beta_upper):
            comp_frac = float(1.0 - beta_upper)
            log_contr = float(max(0.0, comp_frac) * xspan[(mask, th)])
            factor = float(10.0 ** log_contr)
        else:
            comp_frac = log_contr = factor = np.nan
        b1 = g[g["beta"] == 1.0]
        beta1_compat = bool(b1["joint_compatible"].iloc[0]) if len(b1) else False
        rows.append(dict(
            mask=mask, threshold=th, mutation_scenario=mut, obs_mode=obs,
            sigma=float(sig), sigma_source=ssrc, is_primary_sigma=bool(isprim),
            n_joint_compatible_betas=int(len(bs)),
            supported_betas="|".join(f"{x:g}" for x in bs),
            beta_lower_supported=beta_lower, beta_upper_supported=beta_upper,
            beta1_compatible=beta1_compat,
            minimum_compensation_fraction=comp_frac,
            minimum_compensation_log10_ne=log_contr,
            minimum_compensation_factor=factor,
            observed_residual_sd_beta1=float(b1["observed_residual_sd_beta"].iloc[0]) if len(b1) else np.nan,
            x_span_log10_nc=float(xspan[(mask, th)]),
            note="supported region on frozen beta/sigma grid; compensation relative to beta=1 (negative means expansion)"
        ))
    # Aggregate additional sigma needed for beta=1 and min compensation across sigma
    agg = []
    for keys, g in compat.groupby(["mask", "threshold", "mutation_scenario", "obs_mode"], sort=True):
        beta1_ok = g[(g["beta"] == 1.0) & g["joint_compatible"]]
        if len(beta1_ok):
            minsig = float(beta1_ok["sigma"].min())
        else:
            minsig = np.nan
        allok = g[g["joint_compatible"]]
        # minimum compensation needed across sigma: smallest 1-beta_upper >= 0 if any beta_upper<=1
        regions = []
        for sig, sg in g.groupby("sigma"):
            bsub = sg[sg["joint_compatible"]]["beta"]
            if len(bsub):
                regions.append((float(bsub.max()), float(sig)))
        if regions:
            # choose highest beta compatible under any sigma; compensation=1-beta_upper if below 1
            bu = max(x[0] for x in regions)
            comp = float(max(0.0, 1.0 - bu))
            logc = float(comp * xspan[(keys[0], keys[1])])
            fact = float(10.0 ** logc)
        else:
            bu = comp = logc = fact = np.nan
        agg.append(dict(mask=keys[0], threshold=keys[1], mutation_scenario=keys[2], obs_mode=keys[3],
                        min_sigma_grid_compatible_beta1=minsig,
                        max_beta_supported_any_sigma=bu,
                        minimum_compensation_fraction_any_sigma=comp,
                        minimum_compensation_log10_ne_any_sigma=logc,
                        minimum_compensation_factor_any_sigma=fact,
                        n_compatible_beta_sigma_pairs=int(g["joint_compatible"].sum())))
    return pd.DataFrame(rows), pd.DataFrame(agg)


def mutation_sensitivity_table(frames, lower_h, muts, x0):
    rows = []
    for mask, d in frames.items():
        for th, name, flag in [(1e9, "Nc>=1e9", "high_1e9"), (1e10, "Nc>=1e10", "high_1e10")]:
            sub = d[d[flag]].sort_values("species").reset_index(drop=True)
            for mut in muts:
                obs = collect_observed_subset(sub, mut, [0.0, 1.0], x0)
                for b in (0.0, 1.0):
                    st = obs["by_beta"][b]
                    H = obs["H"]; ed = edge_stats(H, lower_h[mask])
                    rows.append(dict(mask=mask, threshold=name, mutation_scenario=mut["name"],
                                     shift_bird=mut["shift_bird"], shift_fish=mut["shift_fish"],
                                     beta=b, slope_ols=st["slope"], residual_sd_beta=st["residual_sd"],
                                     a_beta=st["a_beta"], log10_H_sd=float(np.std(np.log10(H), ddof=1)),
                                     absolute_H_sd=float(np.std(H, ddof=1)),
                                     upper_edge_T=ed["upper_edge_T"], range_ratio=ed["range_ratio"]))
    return pd.DataFrame(rows)


def observation_table(frames, x0, sigma_ref):
    rows = []
    for mask, d in frames.items():
        for th, name, flag in [(1e9, "Nc>=1e9", "high_1e9"), (1e10, "Nc>=1e10", "high_1e10")]:
            sub = d[d[flag]].sort_values("species").reset_index(drop=True)
            for _, r in sub.iterrows():
                rows.append(dict(mask=mask, threshold=name, species=r["species"], clade=r["clade"],
                                 nc=r["nc"], pi_total=r["H"], log10_var_total=r["obs_var"],
                                 precision_status=r["obs_precision_status"],
                                 relative_se_total=r["obs_relative_se"],
                                 has_obs_proxy=bool(r["has_obs_proxy"]),
                                 note="Stage 1 descriptive log10 variance proxy; scenario assumption, not established lower bound"))
            for b in (0.0, 1.0):
                Y_adj = sub["Y_adj"].to_numpy(float); X = sub["X"].to_numpy(float)
                st = ols_stats(Y_adj, X, b, x0)
                mean_obs = float(np.mean(sub["obs_var"].to_numpy(float)))
                raw_var = (st["residual_sd"] or 0.0) ** 2
                adj_var = max(raw_var - mean_obs, 0.0)
                rows.append(dict(mask=mask, threshold=name, species="__group_summary__", clade="",
                                 nc=np.nan, pi_total=np.nan, log10_var_total=mean_obs,
                                 precision_status=f"n={len(sub)}", relative_se_total=np.nan,
                                 has_obs_proxy=bool(np.any(sub["has_obs_proxy"])),
                                 beta=b, raw_residual_sd=st["residual_sd"],
                                 mean_obs_var=mean_obs, observation_adjusted_residual_sd=float(np.sqrt(adj_var)),
                                 note="observation uncertainty propagation summary; group mean Stage 1 proxy"))
    return pd.DataFrame(rows)


def census_interval_sensitivity(frames, lower_h, x0, sigma_ref):
    rows = []
    for mask, d in frames.items():
        for th, name, flag in [(1e9, "Nc>=1e9", "high_1e9"), (1e10, "Nc>=1e10", "high_1e10")]:
            sub = d[d[flag]].sort_values("species").reset_index(drop=True)
            iv = sub[sub["has_census_interval"]].sort_values("species")
            seed_census = int(SEED_MAIN + 9000)
            iv_species = "|".join(iv["species"].astype(str))
            for scen in ("point", "low_endpoint", "high_endpoint", "log_midpoint"):
                s = sub.copy()
                if scen != "point" and len(iv):
                    if scen == "low_endpoint":
                        vals = s.loc[s["has_census_interval"], "census_interval_low"].to_numpy(float)
                    elif scen == "high_endpoint":
                        vals = s.loc[s["has_census_interval"], "census_interval_high"].to_numpy(float)
                    else:
                        vals = np.sqrt(s.loc[s["has_census_interval"], "census_interval_low"].to_numpy(float) *
                                       s.loc[s["has_census_interval"], "census_interval_high"].to_numpy(float))
                    s.loc[s["has_census_interval"], "nc"] = vals
                    s.loc[s["has_census_interval"], "X"] = np.log10(vals)
                for b in (0.0, 1.0):
                    st = ols_stats(s["Y_adj"].to_numpy(float), s["X"].to_numpy(float), b, x0)
                    ed = edge_stats(s["H"].to_numpy(float), lower_h[mask])
                    rows.append(dict(mask=mask, threshold=name, scenario=scen, beta=b,
                                     n_interval_species=int(len(iv)),
                                     n_high=len(s),
                                     interval_coverage=float(len(iv) / len(s)) if len(s) else np.nan,
                                     slope_ols=st["slope"], residual_sd_beta=st["residual_sd"],
                                     log10_H_sd=float(np.std(np.log10(s["H"]), ddof=1)),
                                     absolute_H_sd=float(np.std(s["H"], ddof=1)),
                                     upper_edge_T=ed["upper_edge_T"],
                                     census_draw_seed=seed_census,
                                     census_draw_digest="",
                                     interval_species=iv_species,
                                     note="archived census interval endpoint substitution; exploratory, not causal census correction; only 2/9 high species have intervals"))
            # simulation draws log-uniform Nc within interval for interval species only
            if len(iv) > 0:
                # paired masks draw the same log-uniform census multipliers for shared interval species
                rng = np.random.default_rng(seed_census)
                Bc = 2000
                draws = rng.uniform(0, 1, (Bc, len(iv)))
                lo = iv["census_interval_low"].to_numpy(float); hi = iv["census_interval_high"].to_numpy(float)
                nc_draw = 10.0 ** (np.log10(lo)[None, :] + draws * (np.log10(hi) - np.log10(lo))[None, :])
                census_draw_digest = hashlib.sha256(np.ascontiguousarray(nc_draw).tobytes()).hexdigest()
                # compute slopes/resid for beta 0 and 1 for each draw
                base_nc = sub["nc"].to_numpy(float); base_X = sub["X"].to_numpy(float)
                mask_iv = sub["has_census_interval"].to_numpy(bool)
                Y = sub["Y_adj"].to_numpy(float)
                for b in (0.0, 1.0):
                    slopes = []
                    resids = []
                    for j in range(Bc):
                        xj = base_X.copy(); xj[mask_iv] = np.log10(nc_draw[j])
                        # compute via vector normally small; loop Bc=2000 acceptable
                        xb = xj.mean(); yb = Y.mean(); sxx = np.sum((xj - xb) ** 2)
                        sl = float(np.sum((xj - xb) * (Y - yb)) / sxx)
                        ab = float(np.mean(Y - b * (xj - x0)))
                        rb = Y - (ab + b * (xj - x0))
                        slopes.append(sl); resids.append(float(np.std(rb, ddof=1)))
                    rows.append(dict(mask=mask, threshold=name, scenario="loguniform_census_draws", beta=b,
                                     n_interval_species=int(len(iv)), n_high=len(sub),
                                     interval_coverage=float(len(iv) / len(sub)),
                                     slope_ols=float(np.median(slopes)),
                                     slope_q025=float(np.quantile(slopes, 0.025)),
                                     slope_q975=float(np.quantile(slopes, 0.975)),
                                     residual_sd_beta=float(np.median(resids)),
                                     residual_sd_q025=float(np.quantile(resids, 0.025)),
                                     residual_sd_q975=float(np.quantile(resids, 0.975)),
                                     census_draw_seed=seed_census,
                                     census_draw_digest=census_draw_digest,
                                     interval_species=iv_species,
                                     note="census interval log-uniform paired-mask propagation scenario; same draws for both masks; only interval species vary; Monte Carlo B=2000"))
    return pd.DataFrame(rows)


def technical_sensitivity(frames, lower_h, x0, rho_mask):
    rows = []
    for mask, d in frames.items():
        for th, name, flag in [(1e9, "Nc>=1e9", "high_1e9"), (1e10, "Nc>=1e10", "high_1e10")]:
            sub = d[d[flag]].sort_values("species").reset_index(drop=True)
            for b in (0.0, 1.0):
                for i in range(len(sub)):
                    s = sub.drop(index=sub.index[i])
                    st = ols_stats(s["Y_adj"].to_numpy(float), s["X"].to_numpy(float), b, x0)
                    ed = edge_stats(s["H"].to_numpy(float), lower_h[mask])
                    rows.append(dict(mask=mask, threshold=name, analysis="leave_one_high_species_out",
                                     beta=b, omitted_species=sub.iloc[i]["species"], n_high=len(s),
                                     slope_ols=st["slope"], residual_sd_beta=st["residual_sd"],
                                     a_beta=st["a_beta"],
                                     log10_H_sd=float(np.std(np.log10(s["H"]), ddof=1)),
                                     absolute_H_sd=float(np.std(s["H"], ddof=1)),
                                     upper_edge_T=ed["upper_edge_T"], range_ratio=ed["range_ratio"]))
    for th, name, flag in [(1e9, "Nc>=1e9", "high_1e9"), (1e10, "Nc>=1e10", "high_1e10")]:
        for b in (0.0, 1.0):
            res = {}
            for mask in ("legacy_primary", "current_paf_matched"):
                sub = frames[mask][frames[mask][flag]].sort_values("species").reset_index(drop=True)
                st = ols_stats(sub["Y_adj"].to_numpy(float), sub["X"].to_numpy(float), b, x0)
                ed = edge_stats(sub["H"].to_numpy(float), lower_h[mask])
                res[mask] = dict(st, log10_H_sd=float(np.std(np.log10(sub["H"]), ddof=1)),
                                 absolute_H_sd=float(np.std(sub["H"], ddof=1)),
                                 upper_edge_T=ed["upper_edge_T"], range_ratio=ed["range_ratio"])
            rows.append(dict(mask="both", threshold=name, analysis="mask_difference",
                             beta=b, omitted_species="",
                             n_high=int((frames["legacy_primary"][flag]).sum()),
                             slope_ols=res["current_paf_matched"]["slope"] - res["legacy_primary"]["slope"],
                             residual_sd_beta=res["current_paf_matched"]["residual_sd"] - res["legacy_primary"]["residual_sd"],
                             a_beta=res["current_paf_matched"]["a_beta"] - res["legacy_primary"]["a_beta"],
                             log10_H_sd=res["current_paf_matched"]["log10_H_sd"] - res["legacy_primary"]["log10_H_sd"],
                             absolute_H_sd=res["current_paf_matched"]["absolute_H_sd"] - res["legacy_primary"]["absolute_H_sd"],
                             upper_edge_T=res["current_paf_matched"]["upper_edge_T"] - res["legacy_primary"]["upper_edge_T"],
                             range_ratio=res["current_paf_matched"]["range_ratio"] - res["legacy_primary"]["range_ratio"]))
    rows.append(dict(mask="both", threshold="all", analysis="paired_mask_lower_reference_residual_correlation",
                     beta=np.nan, omitted_species="", n_high=np.nan, slope_ols=np.nan,
                     residual_sd_beta=np.nan, a_beta=rho_mask, log10_H_sd=np.nan,
                     absolute_H_sd=np.nan, upper_edge_T=np.nan, range_ratio=np.nan))
    return pd.DataFrame(rows)

def run_phylogeny(frames, x0):
    inp = []
    for mask, d in frames.items():
        sub = d[d["high_1e9"]].sort_values("species")
        for _, r in sub.iterrows():
            inp.append(dict(mask=mask, key=r["key"], species=r["species"], X=float(r["X"]),
                            Y_adj=float(r["Y_adj"]), clade=r["clade"]))
    ip = OUT / "stage2_phylogeny_input.tsv"
    pd.DataFrame(inp).to_csv(ip, sep="\t", index=False)
    rscript = OUT / "phylo_sensitivity.R"
    rscript.write_text('''#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ape)})
args <- commandArgs(trailingOnly=TRUE)
d <- read.delim(args[1], sep="\\t", stringsAsFactors=FALSE)
tree <- read.tree(args[2])
out <- list()
for (m in unique(d$mask)) {
  dm <- d[d$mask == m, , drop=FALSE]
  dm <- dm[dm$key %in% tree$tip.label, , drop=FALSE]
  dm <- dm[!duplicated(dm$key), , drop=FALSE]
  if (nrow(dm) < 3) next
  htr <- keep.tip(tree, dm$key)
  dm <- dm[match(htr$tip.label, dm$key), , drop=FALSE]
  stopifnot(all(dm$key == htr$tip.label))
  x <- dm$X; names(x) <- dm$key
  y <- dm$Y_adj; names(y) <- dm$key
  px <- pic(x, htr); py <- pic(y, htr)
  fit <- lm(py ~ px - 1); sm <- summary(fit)
  ols <- lm(dm$Y_adj ~ dm$X)
  out[[length(out)+1]] <- data.frame(mask=m, n_high_taxa=nrow(dm), n_contrasts=length(px),
    raw_slope_ols=as.numeric(coef(ols)[2]),
    pic_slope_logNc=as.numeric(coef(fit)[1]),
    pic_slope_se=as.numeric(sm$coefficients[1,"Std. Error"]),
    pic_resid_sd=sd(residuals(fit)),
    pic_r_squared=as.numeric(sm$r.squared),
    high_taxa=paste(dm$key, collapse="|"),
    method="named-tip phylogenetic independent contrasts on minimum subtree",
    note="exploratory phylogenetic sensitivity; high-census n=9; small clade sample; not used for primary compatibility",
    stringsAsFactors=FALSE)
}
res <- do.call(rbind, out)
write.table(res, args[3], sep="\\t", row.names=FALSE, quote=FALSE)
''')
    outp = OUT / "stage2_phylogeny_sensitivity.tsv"
    tree = ROOT / "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
    subprocess.check_call(["Rscript", str(rscript), str(ip), str(tree), str(outp)],
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return pd.read_csv(outp, sep="\t")


def validation_table(frames, compat, sigma_row_ref, mut_baseline, x0, rho_mask):
    rows = []
    lower_h = {m: frames[m].loc[frames[m]["lower_reference"], "H"].to_numpy(float) for m in frames}
    sig = float(sigma_row_ref["sigma"])
    full_species = frames["legacy_primary"].loc[frames["legacy_primary"]["high_1e9"], "species"].sort_values().tolist()
    nested_species = frames["legacy_primary"].loc[frames["legacy_primary"]["high_1e10"], "species"].sort_values().tolist()
    nested_idx = np.array([full_species.index(sp) for sp in nested_species], dtype=int)
    threshold_specs = [(1e9, "Nc>=1e9", None), (1e10, "Nc>=1e10", nested_idx)]
    true_betas_cal = [0.0, 0.5, 1.0]
    power_true_betas = [0.0, 0.25, 0.5, 0.75]
    all_true = sorted(set(true_betas_cal + power_true_betas))
    for oi, obs_mode in enumerate(("zero", "stage1_proxy")):
        full_frames = {m: frames[m][frames[m]["high_1e9"]].sort_values("species").reset_index(drop=True)
                       for m in ("legacy_primary", "current_paf_matched")}
        assert list(full_frames["legacy_primary"]["species"]) == full_species
        assert list(full_frames["current_paf_matched"]["species"]) == full_species
        ol_full = full_frames["legacy_primary"]["obs_var"].to_numpy(float) if obs_mode == "stage1_proxy" else np.zeros(len(full_species))
        oc_full = full_frames["current_paf_matched"]["obs_var"].to_numpy(float) if obs_mode == "stage1_proxy" else np.zeros(len(full_species))
        for true_beta in all_true:
            seed_val = int(SEED_VAL + 100 * oi + int(round(true_beta * 1000)))
            rng = np.random.default_rng(seed_val)
            eps_leg_full, eps_cur_full = _paired_noise(B_VAL, len(full_species), sig, ol_full, oc_full, rho_mask, rng)
            for th, th_name, idx in threshold_specs:
                use_idx = np.arange(len(full_species)) if idx is None else np.asarray(idx, dtype=int)
                subs = {}
                for mask in ("legacy_primary", "current_paf_matched"):
                    subs[mask] = full_frames[mask].iloc[use_idx].reset_index(drop=True)
                X_by_mask = {m: subs[m]["X"].to_numpy(float) for m in subs}
                H_obs_by = {m: subs[m]["H"].to_numpy(float) for m in subs}
                logmu_by = {m: subs[m]["log10_mu_clade"].to_numpy(float) for m in subs}
                eps_by_mask = {}
                for mask, ef in (("legacy_primary", eps_leg_full), ("current_paf_matched", eps_cur_full)):
                    es = ef[:, use_idx].copy()
                    es = es - es.mean(axis=1, keepdims=True)
                    eps_by_mask[mask] = es
                for mask in ("legacy_primary", "current_paf_matched"):
                    X = X_by_mask[mask]; Xc = X - x0
                    lm = logmu_by[mask]
                    Y_obs = subs[mask]["Y"].to_numpy(float)
                    Y_adj_obs = Y_obs - lm
                    eps = eps_by_mask[mask]
                    a_true = float(np.mean(Y_adj_obs - true_beta * Xc))
                    Y_adj_sim = a_true + true_beta * Xc[None, :] + eps
                    Y_sim = Y_adj_sim + lm[None, :]
                    theta_sim = 4.0 * np.power(10.0, Y_sim)
                    H_sim = theta_sim / (1.0 + (4.0 / 3.0) * theta_sim)
                    xb = X.mean(); sxx = float(np.sum((X - xb) ** 2))
                    slope_sim = true_beta + (eps @ (X - xb)) / sxx
                    logh = np.log10(H_sim)
                    log_sd_sim = np.std(logh, axis=1, ddof=1)
                    abs_sd_sim = np.std(H_sim, axis=1, ddof=1)
                    Hbar = np.mean(H_sim, axis=1); lo = lower_h[mask]
                    shift = Hbar - np.mean(lo); upper_ref = np.max(lo) + shift; lower_ref = np.min(lo) + shift
                    maxH = np.max(H_sim, axis=1); minH = np.min(H_sim, axis=1)
                    Tedge = np.minimum(1.0 - maxH / upper_ref, minH / lower_ref - 1.0)
                    # Precompute candidate-beta-specific residual dispersion at tested beta
                    def _resid_sd_cand(cand_beta):
                        a_c = np.mean(Y_adj_sim - cand_beta * Xc[None, :], axis=1)
                        r_c = Y_adj_sim - (a_c[:, None] + cand_beta * Xc[None, :])
                        return np.std(r_c, axis=1, ddof=1)
                    for cand_label, cand_beta in (("calibration_at_true_beta", true_beta), ("reject_beta1", 1.0)):
                        if cand_label == "calibration_at_true_beta" and true_beta not in true_betas_cal:
                            continue
                        if cand_label == "reject_beta1" and true_beta not in power_true_betas:
                            continue
                        g = compat[(compat["mask"] == mask) & (compat["threshold"] == th_name) &
                                   (compat["beta"] == cand_beta) & (compat["sigma"] == sig) &
                                   (compat["mutation_scenario"] == "baseline") & (compat["obs_mode"] == obs_mode)]
                        if len(g) == 0:
                            continue
                        g = g.iloc[0]
                        sim_vals = {
                            "slope_ols": slope_sim,
                            "residual_sd_beta": _resid_sd_cand(cand_beta),
                            "log10_H_sd": log_sd_sim,
                            "absolute_H_sd": abs_sd_sim,
                            "upper_edge_T": Tedge,
                        }
                        rej = {}; outside_cols = []
                        for stat in CORE_STATS:
                            qlo = float(g[f"sim_{stat}_q025"]); qhi = float(g[f"sim_{stat}_q975"])
                            out = (sim_vals[stat] < qlo) | (sim_vals[stat] > qhi)
                            rej[stat] = float(np.mean(out)); outside_cols.append(out)
                        joint_rej = float(np.mean(np.any(np.column_stack(outside_cols), axis=1)))
                        row = dict(mask=mask, threshold=th_name, obs_mode=obs_mode,
                                   true_beta=float(true_beta), candidate_beta=float(cand_beta),
                                   comparison=cand_label, sigma=float(sig), B_validation=B_VAL,
                                   seed=seed_val,
                                   joint_rejection_rate=joint_rej,
                                   mcse_joint_rejection=float(np.sqrt(max(joint_rej * (1 - joint_rej), 0) / B_VAL)))
                        for st in CORE_STATS:
                            row[f"rejection_rate_{st}"] = rej[st]
                            row[f"mcse_{st}"] = float(np.sqrt(max(rej[st] * (1 - rej[st]), 0) / B_VAL))
                        rows.append(row)
    return pd.DataFrame(rows)

def main():
    frames, mu_by_clade, muts_df, X0, inter_map = load_inputs()
    muts = mutation_scenarios(mu_by_clade, muts_df)
    lower_h = {m: frames[m].loc[frames[m]["lower_reference"], "H"].to_numpy(float) for m in frames}
    ref = reference_scatter(frames)
    sigma_ref = ref["sigma_ref"]
    srows = sigma_grid(sigma_ref)
    sigma_row_ref = [r for r in srows if r["is_primary"]][0]
    rho_mask = ref["rho_mask"]
    # cohorts
    cohort_rows = []
    for mask, d in frames.items():
        for _, r in d.iterrows():
            cohort_rows.append(dict(
                mask=mask, species=r["species"], key=r["key"], clade=r["clade"], nc=r["nc"],
                X=r["X"], X_minus_X0=r["X_minus_X0"], H=r["H"], theta=r["theta"],
                Y=r["Y"], Y_adj=r["Y_adj"], log10_mu_clade=r["log10_mu_clade"],
                high_1e9=bool(r["high_1e9"]), high_1e10=bool(r["high_1e10"]),
                lower_reference=bool(r["lower_reference"]), transform_valid=bool(r["transform_valid"]),
                obs_var=r["obs_var"], precision_status=r["obs_precision_status"],
                has_census_interval=bool(r["has_census_interval"])))
    pd.DataFrame(cohort_rows).to_csv(OUT / "stage2_cohorts.tsv", sep="\t", index=False)
    pd.DataFrame([dict(parameter="X0", value=X0, note="median log10 Nc of high-primary species")] +
                 [dict(parameter=k, value=v, note="reference scatter/diagnostics") for k, v in ref.items()
                  if k not in ("fit_species", "assumptions")] +
                 [dict(parameter="reference_fit_species", value=ref["fit_species"], note=""),
                  dict(parameter="reference_assumptions", value=ref["assumptions"], note="")] +
                 [dict(parameter=f"mutation_shift_{m['name']}", value=f"bird={m['shift_bird']};fish={m['shift_fish']}", note="mutation calibration sensitivity")
                  for m in muts]
                 ).to_csv(OUT / "stage2_reference_and_parameters.tsv", sep="\t", index=False)
    obs = observed_table(frames, lower_h, muts, X0, sigma_ref, srows, rho_mask)
    obs.to_csv(OUT / "stage2_observed_stats.tsv", sep="\t", index=False)
    mu_tab = mutation_sensitivity_table(frames, lower_h, muts, X0)
    mu_tab.to_csv(OUT / "stage2_mutation_sensitivity.tsv", sep="\t", index=False)
    ot = observation_table(frames, X0, sigma_ref)
    ot.to_csv(OUT / "stage2_observation_uncertainty.tsv", sep="\t", index=False)
    compat, sim_store = run_model_simulation(frames, obs, X0, sigma_ref, srows, muts, mu_by_clade, rho_mask)
    compat.to_csv(OUT / "stage2_model_compatibility.tsv", sep="\t", index=False)
    regions, agg = beta_scatter_region(compat, frames, X0)
    regions.to_csv(OUT / "stage2_beta_scatter_region.tsv", sep="\t", index=False)
    agg.to_csv(OUT / "stage2_beta_scatter_region_summary.tsv", sep="\t", index=False)
    ci = census_interval_sensitivity(frames, lower_h, X0, sigma_ref)
    ci.to_csv(OUT / "stage2_census_interval_sensitivity.tsv", sep="\t", index=False)
    tech = technical_sensitivity(frames, lower_h, X0, rho_mask)
    tech.to_csv(OUT / "stage2_technical_sensitivity.tsv", sep="\t", index=False)
    phylo = run_phylogeny(frames, X0)
    upper = compat[(compat["sigma"] == sigma_ref) & (compat["mutation_scenario"] == "baseline")].copy()
    upper["upper_edge_p_upper_tail"] = upper["sim_upper_edge_T_p_high"]
    upper["upper_edge_supported"] = bool(False) if len(upper) == 0 else (
        (upper["upper_edge_p_upper_tail"] <= 0.05) & (upper["observed_range_ratio"] <= 0.95))
    upper.to_csv(OUT / "stage2_upper_edge.tsv", sep="\t", index=False)
    val = validation_table(frames, compat, sigma_row_ref, muts[0], X0, rho_mask)
    val.to_csv(OUT / "stage2_simulation_validation.tsv", sep="\t", index=False)
    diag = []
    for keys, g in compat.groupby(["mask", "threshold", "mutation_scenario", "obs_mode"], sort=True):
        diag.append(dict(mask=keys[0], threshold=keys[1], mutation_scenario=keys[2], obs_mode=keys[3],
                         n_scenarios=len(g), B=g["B"].iloc[0],
                         max_marginal_mcse_p_two=float(g["max_marginal_mcse_p_two"].max()),
                         min_interval_margin_endpoint_mcse=float(g["min_interval_margin_endpoint_mcse"].min()) if g["min_interval_margin_endpoint_mcse"].notna().any() else np.nan,
                         n_joint_compatible=int(g["joint_compatible"].sum()),
                         n_beta1_compatible=int(g[(g["beta"] == 1.0) & g["joint_compatible"]].shape[0]),
                         note="Monte Carlo tail-probability uncertainty summary; B_main frozen"))
    pd.DataFrame(diag).to_csv(OUT / "stage2_simulation_diagnostics.tsv", sep="\t", index=False)
    valjson = dict(
        stage=2, base_stage1="45a7049",
        design_revision="stage2_design.json",
        n_cohort_rows=len(cohort_rows), n_observed_stats=len(obs), n_compat_scenarios=len(compat),
        n_region_rows=len(regions), n_validation_rows=len(val),
        sigma_ref=sigma_ref, rho_mask=rho_mask, X0=X0,
        passes=dict(
            cohorts=bool(len(pd.DataFrame(cohort_rows)) > 0),
            observed_stats=bool(len(obs) > 0 and obs[["slope_ols","residual_sd_beta"]].notna().all().all()),
            simulations=bool(len(compat) > 0 and compat["joint_compatible"].notna().all()),
            regions=bool(len(regions) > 0 and len(agg) > 0),
            validation=bool(len(val) > 0 and np.isfinite(val["joint_rejection_rate"]).all()),
            phylogeny=bool(len(phylo) == 2),
            census_interval=bool(len(ci) > 0),
            technical=bool(len(tech) > 0),
        ))
    (OUT / "stage2_validation.json").write_text(json.dumps(valjson, indent=2))
    print(json.dumps(valjson, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
