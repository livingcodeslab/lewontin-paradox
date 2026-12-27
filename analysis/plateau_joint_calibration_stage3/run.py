#!/usr/bin/env python3
"""Stage 3 omnibus calibration and joint compatibility analysis (frozen protocol stage3_design.json)."""
from __future__ import annotations
import hashlib
import importlib.util
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "analysis"))
# Load Stage 2 implementation as a library (no main side effects).
_spec = importlib.util.spec_from_file_location("stage2_run", ROOT / "analysis/plateau_level_matched_stage2/run.py")
s2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s2)

D = json.loads((OUT / "stage3_design.json").read_text())
BETA_GRID = tuple(float(x) for x in D["model"]["beta_grid"])
SIGMA_FIXED = tuple(float(x) for x in D["model"]["sigma_fixed"])
SIGMA_MULT = tuple(float(x) for x in D["model"]["sigma_multipliers_of_sigma_ref"])
CORE = tuple(D["omnibus_statistic"]["core_statistics"])
B_CAL = int(D["omnibus_statistic"]["calibration_budgets"]["B_cal"])
B_TEST = int(D["omnibus_statistic"]["calibration_budgets"]["B_test"])
B_TOTAL = B_CAL + B_TEST
SEED_PRIMARY = int(D["omnibus_statistic"]["calibration_budgets"]["seed_primary"])
B_SENS_CAL = int(D["sensitivity_grid"]["budgets"]["B_cal"])
B_SENS_TEST = int(D["sensitivity_grid"]["budgets"]["B_test"])
B_SENS_TOTAL = B_SENS_CAL + B_SENS_TEST
SEED_SENS = int(D["sensitivity_grid"]["budgets"]["seed_sensitivity"])
B_VAL = int(D["validation"]["B_val"])
SEED_VAL = int(D["validation"]["seed_validation"])
B_PATTERN = int(D["cohort_discrepancy"]["B_pattern"])
SEED_PATTERN = int(D["cohort_discrepancy"]["seed_pattern"])
B_COMP = int(D["composite_model_adequacy"]["budgets"]["B_comp"])
SEED_COMP = int(D["composite_model_adequacy"]["budgets"]["seed_composite"])
import re as _re
_nr = str(D["direct_cohort_contrast"]["null_reference"])
B_CONTRAST = int(_re.search(r"B_contrast=(\d+)", _nr).group(1))
SEED_CONTRAST = int(_re.search(r"seed_contrast=(\d+)", _nr).group(1))
_m = _re.search(r"sigma multipliers \[([0-9., ]+)\]", _nr)
CONTRAST_MULTIPLIERS = [float(x) for x in _m.group(1).split(",")] if _m else [0.5, 0.75, 1.0, 1.25, 1.5]
B_LOO_CAL = int(D["leave_one_out"]["budgets"]["B_loo_cal"])
B_LOO_TEST = int(D["leave_one_out"]["budgets"]["B_loo_test"])
SEED_LOO = int(D["leave_one_out"]["budgets"]["seed_loo"])
SEED_CENSUS = 20270110


def load_all():
    frames, mu_by_clade, muts_df, X0, inter_map = s2.load_inputs()
    ref = s2.reference_scatter(frames)
    rho = float(ref["rho_mask"])
    sigma_ref = float(ref["sigma_ref"])
    muts = s2.mutation_scenarios(mu_by_clade, muts_df)
    # full nine-species ordering and nested index
    full_leg = frames["legacy_primary"][frames["legacy_primary"]["high_1e9"]].sort_values("species").reset_index(drop=True)
    full_species = full_leg["species"].astype(str).tolist()
    nested_species = frames["legacy_primary"][frames["legacy_primary"]["high_1e10"]].sort_values("species")["species"].astype(str).tolist()
    nested_idx = np.array([full_species.index(sp) for sp in nested_species], dtype=int)
    lower_h = {m: frames[m].loc[frames[m]["lower_reference"], "H"].to_numpy(float) for m in frames}
    obs_full = {m: frames[m][frames[m]["high_1e9"]].sort_values("species")["obs_var"].to_numpy(float)
                for m in frames}
    return dict(frames=frames, ref=ref, rho=rho, sigma_ref=sigma_ref, X0=float(X0), inter_map=inter_map,
                muts=muts, full_species=full_species, nested_species=nested_species,
                nested_idx=nested_idx, lower_h=lower_h, obs_full=obs_full)


def sigma_grid(sigma_ref):
    vals = {}
    for x in list(SIGMA_FIXED) + [sigma_ref] + [float(k) * sigma_ref for k in SIGMA_MULT]:
        vals.setdefault(round(float(x), 12), float(x))
    return [vals[k] for k in sorted(vals)]


def shift_for_mut(sub_clades, mut):
    return np.where(sub_clades == "Birds", float(mut["shift_bird"]), float(mut["shift_fish"]))


def subset_data(data, mask, idx, mut):
    f = data["frames"][mask]
    full = f[f["high_1e9"]].sort_values("species").reset_index(drop=True)
    use = full if idx is None else full.iloc[np.asarray(idx, int)].reset_index(drop=True)
    clades = use["clade"].astype(str).to_numpy()
    logmu = use["log10_mu_clade"].to_numpy(float) + shift_for_mut(clades, mut)
    Y_obs = use["Y"].to_numpy(float)
    H_obs = use["H"].to_numpy(float)
    X = use["X"].to_numpy(float)
    obs_var = use["obs_var"].to_numpy(float)
    return dict(mask=mask, species=use["species"].astype(str).tolist(),
                clades=clades, X=X, Xc=X - data["X0"],
                Y_obs=Y_obs, Y_adj_obs=Y_obs - logmu, H_obs=H_obs,
                logmu=logmu, obs_var=obs_var, lower_h=data["lower_h"][mask])


def paired_full_eps(data, B, sigma, obs_mode, rng):
    ol = np.zeros(9); oc = np.zeros(9)
    if obs_mode == "stage1_proxy":
        ol = data["obs_full"]["legacy_primary"]; oc = data["obs_full"]["current_paf_matched"]
    el, ec = s2._paired_noise(B, 9, float(sigma), ol, oc, data["rho"], rng)
    return el, ec


def build_simulated(data, sub, eps_full, true_beta):
    """Build Y_adj_sim/H_sim for a mask/threshold subset from full-nine paired draws."""
    eps = eps_full[:, :]
    if len(sub["species"]) != eps.shape[1]:
        # idx reconstructed by matching species order in full species list
        pass
    eps = eps - eps.mean(axis=1, keepdims=True)
    Xc = sub["Xc"]
    a_sim = float(np.mean(sub["Y_adj_obs"] - true_beta * Xc))
    Y_adj_sim = a_sim + true_beta * Xc[None, :] + eps
    Y_sim = Y_adj_sim + sub["logmu"][None, :]
    theta = 4.0 * np.power(10.0, Y_sim)
    H_sim = theta / (1.0 + (4.0 / 3.0) * theta)
    return Y_adj_sim, H_sim


def core_stats_matrix(Y_adj, H, X, beta, lower_h):
    Y_adj = np.asarray(Y_adj, float); H = np.asarray(H, float)
    if Y_adj.ndim == 1:
        Y_adj = Y_adj[None, :]; H = H[None, :]
    B = Y_adj.shape[0]; X = np.asarray(X, float)
    xb = X.mean(); sxx = float(np.sum((X - xb) ** 2))
    yb = Y_adj.mean(axis=1, keepdims=True)
    slope = ((Y_adj - yb) @ (X - xb)) / sxx
    a_c = np.mean(Y_adj - beta * (X - xb)[None, :], axis=1, keepdims=True)
    resid = Y_adj - a_c - beta * (X - xb)[None, :]
    rsd = np.std(resid, axis=1, ddof=1)
    logh = np.log10(H)
    logsd = np.std(logh, axis=1, ddof=1)
    abssd = np.std(H, axis=1, ddof=1)
    lo = np.asarray(lower_h, float)
    Hbar = np.mean(H, axis=1)
    shift = Hbar - np.mean(lo)
    upper_ref = np.max(lo) + shift
    lower_ref = np.min(lo) + shift
    maxH = np.max(H, axis=1); minH = np.min(H, axis=1)
    short = 1.0 - maxH / upper_ref
    elev = minH / lower_ref - 1.0
    T = np.minimum(short, elev)
    return np.column_stack([slope, rsd, logsd, abssd, T])


def empirical_p_two(sorted_arr, values):
    values = np.asarray(values, float)
    n = len(sorted_arr)
    nl = np.searchsorted(sorted_arr, values, side="left")
    nr = np.searchsorted(sorted_arr, values, side="right")
    F = (nr + 0.5 * (nr - nl)) / n
    F = np.clip(F, 0.0, 1.0)
    return np.minimum(1.0, 2.0 * np.minimum(F, 1.0 - F)), F


def build_calibration_record(cal_stats, test_stats, obs_stats):
    sorted_cal = [np.sort(cal_stats[:, j]) for j in range(5)]
    q025 = np.array([np.quantile(a, 0.025) for a in sorted_cal])
    q975 = np.array([np.quantile(a, 0.975) for a in sorted_cal])
    med = np.array([np.median(a) for a in sorted_cal])
    # null test M
    ps_test = np.empty((test_stats.shape[0], 5))
    for j in range(5):
        ps_test[:, j], _ = empirical_p_two(sorted_cal[j], test_stats[:, j])
    M_test = np.min(ps_test, axis=1)
    test_M_sorted = np.sort(M_test)
    ps_obs = np.empty(5); F_obs = np.empty(5)
    for j in range(5):
        x = float(obs_stats[j])
        nl = int(np.searchsorted(sorted_cal[j], x, side="left"))
        nr = int(np.searchsorted(sorted_cal[j], x, side="right"))
        F = min(1.0, max(0.0, (nr + 0.5 * (nr - nl)) / len(sorted_cal[j])))
        F_obs[j] = F
        ps_obs[j] = min(1.0, 2.0 * min(F, 1.0 - F))
    M_obs = float(np.min(ps_obs))
    p_omni = float((1.0 + np.searchsorted(test_M_sorted, M_obs, side="right")) / (len(test_M_sorted) + 1.0))
    orig = bool(np.all((obs_stats >= q025) & (obs_stats <= q975)))
    return dict(sorted_cal=sorted_cal, q025=q025, q975=q975, med=med, test_M_sorted=test_M_sorted,
                ps_obs=ps_obs, F_obs=F_obs, M_obs=M_obs, p_omni=p_omni, original_compatible=orig,
                B_cal=len(cal_stats), B_test=len(test_stats))


def observed_stats_for(sub, beta):
    return core_stats_matrix(sub["Y_adj_obs"], sub["H_obs"], sub["X"], float(beta), sub["lower_h"])[0]

def _build_sim_from_eps(data, sub, eps_full, idx, true_beta):
    eps = (eps_full if idx is None else eps_full[:, np.asarray(idx, int)]).copy()
    eps -= eps.mean(axis=1, keepdims=True)
    Xc = sub["Xc"]
    a_sim = float(np.mean(sub["Y_adj_obs"] - true_beta * Xc))
    Y_adj = a_sim + true_beta * Xc[None, :] + eps
    Y = Y_adj + sub["logmu"][None, :]
    theta = 4.0 * np.power(10.0, Y)
    H = theta / (1.0 + (4.0 / 3.0) * theta)
    return Y_adj, H


def _primary_scenario(data, subs, eps_leg, eps_cur, mask, thn, idx, beta, sigma, seed):
    sub = subs[(mask, thn)]
    eps = eps_cur if mask == "current_paf_matched" else eps_leg
    Y_adj, H = _build_sim_from_eps(data, sub, eps, idx, beta)
    stats = core_stats_matrix(Y_adj, H, sub["X"], beta, sub["lower_h"])
    obs = observed_stats_for(sub, beta)
    rec = build_calibration_record(stats[:B_CAL], stats[B_CAL:], obs)
    return rec, obs


def calibration_grid(data):
    sigma_vals = sigma_grid(data["sigma_ref"])
    base_mut = data["muts"][0]
    subs = {}
    for mask in ("legacy_primary", "current_paf_matched"):
        for thn, idx in (("Nc>=1e9", None), ("Nc>=1e10", data["nested_idx"])):
            subs[(mask, thn)] = subset_data(data, mask, idx, base_mut)
    rows = []
    store = {}
    for si, sigma in enumerate(sigma_vals):
        seed = int(SEED_PRIMARY + 1000 * si)
        rng = np.random.default_rng(seed)
        eps_leg, eps_cur = paired_full_eps(data, B_TOTAL, sigma, "zero", rng)
        for beta in BETA_GRID:
            for mask in ("legacy_primary", "current_paf_matched"):
                for thn, idx in (("Nc>=1e9", None), ("Nc>=1e10", data["nested_idx"])):
                    rec, obs = _primary_scenario(data, subs, eps_leg, eps_cur, mask, thn, idx, beta, sigma, seed)
                    key = (mask, thn, float(beta), float(sigma))
                    store[key] = rec
                    ps = rec["ps_obs"]; F = rec["F_obs"]
                    row = dict(
                        mask=mask, threshold=thn, beta=float(beta), sigma=float(sigma),
                        sigma_index=si, seed_calibration=seed, n_high=len(subs[(mask, thn)]['species']),
                        B_cal=B_CAL, B_test=B_TEST,
                        p_omni=rec["p_omni"],
                        p_omni_mcse=float(math.sqrt(rec["p_omni"] * (1.0 - rec["p_omni"]) / (B_TEST + 1.0))),
                        calibrated_compatible=bool(rec["p_omni"] > 0.05),
                        original_compatible=bool(rec["original_compatible"]),
                        M_obs=rec["M_obs"],
                        min_p_s=float(np.min(ps)),
                        driving_stat=CORE[int(np.argmin(ps))],
                    )
                    for j, s in enumerate(CORE):
                        row[f"obs_{s}"] = float(obs[j])
                        row[f"cal_median_{s}"] = float(rec["med"][j])
                        row[f"cal_q025_{s}"] = float(rec["q025"][j])
                        row[f"cal_q975_{s}"] = float(rec["q975"][j])
                        row[f"p_low_{s}"] = float(F[j])
                        row[f"p_high_{s}"] = float(1.0 - F[j])
                        row[f"p_two_{s}"] = float(ps[j])
                        row[f"direction_{s}"] = "above" if obs[j] > rec["med"][j] else "below"
                    rows.append(row)
    grid = pd.DataFrame(rows)
    return grid, store, sigma_vals, subs


def fixed_reference_table(grid, sigma_ref):
    rows = []
    masksth = grid["mask"].str.cat(grid["threshold"], sep="|").unique()
    for ms in masksth:
        mask, th = ms.split("|")
        sub = grid[(grid["mask"] == mask) & (grid["threshold"] == th) &
                   (np.isclose(grid["sigma"], sigma_ref, atol=1e-9))].sort_values("beta")
        comp = sub[sub["calibrated_compatible"]]
        best_idx = sub["p_omni"].idxmax(); best = sub.loc[best_idx]
        rows.append(dict(
            mask=mask, threshold=th, sigma_ref=float(sigma_ref), n_beta=len(sub),
            n_compatible=int(len(comp)),
            compatible_betas="|".join(f"{x:g}" for x in comp["beta"]),
            beta_min_supported=float(comp["beta"].min()) if len(comp) else np.nan,
            beta_max_supported=float(comp["beta"].max()) if len(comp) else np.nan,
            beta0_compatible=bool(sub.loc[sub["beta"] == 0.0, "calibrated_compatible"].iloc[0]),
            beta1_compatible=bool(sub.loc[sub["beta"] == 1.0, "calibrated_compatible"].iloc[0]),
            best_beta=float(best["beta"]), max_p_omni=float(best["p_omni"]),
            original_n_compatible=int(sub["original_compatible"].sum()),
            original_compatible_betas="|".join(f"{x:g}" for x in sub.loc[sub["original_compatible"], "beta"]),
            note="fixed-reference scatter (sigma=sigma_ref) calibrated omnibus compatibility"))
    return pd.DataFrame(rows)


def free_scatter_table(grid, sigma_ref):
    pairs = grid[grid["calibrated_compatible"]].copy()
    longcols = ["mask", "threshold", "beta", "sigma", "p_omni", "p_omni_mcse", "original_compatible",
                "min_p_s", "driving_stat"]
    longdf = pairs[longcols].sort_values(["mask", "threshold", "beta", "sigma"]).reset_index(drop=True)
    longdf["sigma_ref"] = float(sigma_ref)
    summ = []
    for (mask, th), g in grid.groupby(["mask", "threshold"]):
        comp = g[g["calibrated_compatible"]]
        best = g.loc[g["p_omni"].idxmax()]
        summ.append(dict(
            mask=mask, threshold=th, sigma_ref=float(sigma_ref),
            n_compatible_pairs=int(len(comp)),
            compatible_betas="|".join(f"{x:g}" for x in sorted(comp["beta"].unique())),
            compatible_sigmas="|".join(f"{x:g}" for x in sorted(comp["sigma"].unique())),
            beta_min_supported=float(comp["beta"].min()) if len(comp) else np.nan,
            beta_max_supported=float(comp["beta"].max()) if len(comp) else np.nan,
            sigma_min_supported=float(comp["sigma"].min()) if len(comp) else np.nan,
            sigma_max_supported=float(comp["sigma"].max()) if len(comp) else np.nan,
            best_beta=float(best["beta"]), best_sigma=float(best["sigma"]),
            max_p_omni=float(best["p_omni"]),
            beta0_any_sigma_compatible=bool(((g["beta"] == 0.0) & g["calibrated_compatible"]).any()),
            beta1_any_sigma_compatible=bool(((g["beta"] == 1.0) & g["calibrated_compatible"]).any()),
            original_n_compatible_pairs=int(g["original_compatible"].sum()),
            note="free-scatter calibrated omnibus compatibility region"))
    return longdf, pd.DataFrame(summ)


def contributions_table(grid, sigma_ref):
    rows = []
    sel = grid[(grid["beta"].isin([0.0, 1.0])) & (np.isclose(grid["sigma"], sigma_ref, atol=1e-9))]
    for _, r in sel.iterrows():
        vals = [float(r[f"p_two_{ss}"]) for ss in CORE]
        minv = min(vals); tie_n = int(sum(abs(v - minv) <= 1e-12 for v in vals))
        tied = "|".join(ss for ss, v in zip(CORE, vals) if abs(v - minv) <= 1e-12)
        for s in CORE:
            rows.append(dict(
                mask=r["mask"], threshold=r["threshold"], beta=float(r["beta"]), sigma=float(r["sigma"]),
                statistic=s, observed=float(r[f"obs_{s}"]), calibration_median=float(r[f"cal_median_{s}"]),
                p_low=float(r[f"p_low_{s}"]), p_high=float(r[f"p_high_{s}"]),
                p_two=float(r[f"p_two_{s}"]), tail_direction=str(r[f"direction_{s}"]),
                is_min_p=bool(abs(float(r[f"p_two_{s}"]) - minv) <= 1e-12), min_p_s=float(r["min_p_s"]),
                p_omni=float(r["p_omni"]), calibrated_compatible=bool(r["calibrated_compatible"]),
                original_compatible=bool(r["original_compatible"]),
                n_stats_tied_at_min_p=tie_n, tied_min_p_stats=tied,
                note="component contribution to calibrated omnibus; two-sided empirical tail p; ties at floor limit unique attribution"))
    return pd.DataFrame(rows)

def _nearest_sigma(sig_vals, target):
    i = int(np.argmin(np.abs(np.asarray(sig_vals) - float(target))))
    if abs(sig_vals[i] - target) > 1e-8 * max(1.0, abs(target)):
        raise KeyError(f"sigma {target} not in grid")
    return float(sig_vals[i])


def apply_calibration_record(rec, stats):
    stats = np.asarray(stats, float)
    if stats.ndim == 1:
        stats = stats[None, :]
    B = stats.shape[0]
    ps = np.empty((B, 5))
    for j in range(5):
        ps[:, j], _ = empirical_p_two(rec["sorted_cal"][j], stats[:, j])
    M = np.min(ps, axis=1)
    p = (1.0 + np.searchsorted(rec["test_M_sorted"], M, side="right")) / (len(rec["test_M_sorted"]) + 1.0)
    orig = np.all((stats >= rec["q025"][None, :]) & (stats <= rec["q975"][None, :]), axis=1)
    return ps, M, p, orig


def validation_analysis(data, grid, cal_store, sigma_vals, subs):
    rows = []
    masksth = [("legacy_primary", "Nc>=1e9"), ("legacy_primary", "Nc>=1e10"),
               ("current_paf_matched", "Nc>=1e9"), ("current_paf_matched", "Nc>=1e10")]
    sr = data["sigma_ref"]
    # unique validation true settings and purpose tags
    settings = {}
    size_bs = D["validation"]["size_settings"]["beta"]
    size_mults = D["validation"]["size_settings"]["sigma_multipliers"]
    for b in size_bs:
        for m in size_mults:
            settings.setdefault((float(b), float(m)), set()).add("size")
    p1 = D["validation"]["power_settings"]["reject_beta1"]
    for b in p1["true_beta"]:
        settings.setdefault((float(b), float(p1["true_sigma_multiplier"])), set()).add("reject_beta1")
    p0 = D["validation"]["power_settings"]["distinguish_beta0_from_small_positive"]
    for b in p0["true_beta"]:
        settings.setdefault((float(b), float(p0["true_sigma_multiplier"])), set()).add("distinguish_beta0_from_small_positive")
    ps = D["validation"]["power_settings"]["reject_reference_scatter"]
    for m in ps["true_sigma_multipliers"]:
        settings.setdefault((float(ps["true_beta"][0]), float(m)), set()).add("reject_reference_scatter")
    base_mut = data["muts"][0]
    # validation simulations use same observed level per threshold/mask and paired full-nine draws
    for idx_setting, ((tb, mult), purposes) in enumerate(sorted(settings.items())):
        true_sigma = float(sr * mult)
        seed = int(SEED_VAL + 1000 * idx_setting)
        rng = np.random.default_rng(seed)
        el, ec = paired_full_eps(data, B_VAL, true_sigma, "zero", rng)
        sim_cache = {}
        for mask in ("legacy_primary", "current_paf_matched"):
            efull = ec if mask == "current_paf_matched" else el
            for thn, idx in (("Nc>=1e9", None), ("Nc>=1e10", data["nested_idx"])):
                sub = subs[(mask, thn)]
                Yadj, Hsim = _build_sim_from_eps(data, sub, efull, idx, tb)
                sim_cache[(mask, thn)] = (sub, Yadj, Hsim)
        tests = []
        if "size" in purposes:
            tests.append(("size", tb, true_sigma))
        if "reject_beta1" in purposes:
            tests.append(("reject_beta1", float(p1["candidate_beta"]), float(p1["candidate_sigma_multiplier"] * sr)))
        if "distinguish_beta0_from_small_positive" in purposes:
            tests.append(("distinguish_beta0", float(p0["candidate_beta"]), float(p0["candidate_sigma_multiplier"] * sr)))
        if "reject_reference_scatter" in purposes:
            tests.append(("reject_reference_scatter", float(ps["candidate_beta"]), float(ps["candidate_sigma_multiplier"] * sr)))
        for mask, thn in masksth:
            sub, Yadj, Hsim = sim_cache[(mask, thn)]
            for purpose, cb, cs in tests:
                cs_grid = _nearest_sigma(sigma_vals, cs)
                rec = cal_store[(mask, thn, float(cb), float(cs_grid))]
                stats = core_stats_matrix(Yadj, Hsim, sub["X"], float(cb), sub["lower_h"])
                ps_mat, M, p_omni, orig = apply_calibration_record(rec, stats)
                rej_cal = p_omni <= 0.05
                rej_orig = ~orig
                rc = float(np.mean(rej_cal)); ro = float(np.mean(rej_orig))
                mc = float(math.sqrt(rc * (1 - rc) / B_VAL))
                mo = float(math.sqrt(ro * (1 - ro) / B_VAL))
                row = dict(
                    mask=mask, threshold=thn, purpose=purpose, true_beta=float(tb),
                    true_sigma=float(true_sigma), true_sigma_multiplier=float(mult),
                    candidate_beta=float(cb), candidate_sigma=float(cs_grid),
                    n_val=B_VAL, seed_validation=seed,
                    rejection_rate_calibrated=rc, rejection_rate_original=ro,
                    mcse_calibrated=mc, mcse_original=mo,
                    joint_compatible_rate_calibrated=float(1.0 - rc),
                    joint_compatible_rate_original=float(1.0 - ro),
                    size_tolerance_pass=(bool(abs(rc - 0.05) <= float(D["validation"]["size_tolerance_abs"]))
                                         if purpose == "size" else np.nan),
                    note="independent validation simulation at true model; original rule = all five inside 95% calibration intervals; calibrated = omnibus p<=0.05 rejection")
                rows.append(row)
    val = pd.DataFrame(rows)
    # original vs calibrated summary (same matched simulations)
    ov = val.copy()
    ov["original_minus_calibrated_rejection"] = ov["rejection_rate_original"] - ov["rejection_rate_calibrated"]
    return val, ov


def sensitivity_analysis(data, sigma_vals):
    rows = []
    sr = data["sigma_ref"]
    base = data["muts"][0]
    for mult in D["sensitivity_grid"]["sigma_multipliers"]:
        sigma = float(sr * mult)
        sgrid = _nearest_sigma(sigma_vals, sigma)
        for obs_mode in D["sensitivity_grid"]["observation_modes"]:
            for mut in data["muts"]:
                sidx = int(round(mult * 1000))
                seed = int(SEED_SENS + 100000 * sidx + 1000 * (0 if obs_mode == "zero" else 1) + 100 * data["muts"].index(mut))
                rng = np.random.default_rng(seed)
                el, ec = paired_full_eps(data, B_SENS_TOTAL, sigma, obs_mode, rng)
                for mask in ("legacy_primary", "current_paf_matched"):
                    efull = ec if mask == "current_paf_matched" else el
                    for thn, idx in (("Nc>=1e9", None), ("Nc>=1e10", data["nested_idx"])):
                        sub = subset_data(data, mask, idx, mut)
                        for beta in D["sensitivity_grid"]["beta_values"]:
                            Yadj, Hsim = _build_sim_from_eps(data, sub, efull, idx, float(beta))
                            stats = core_stats_matrix(Yadj, Hsim, sub["X"], float(beta), sub["lower_h"])
                            obs = observed_stats_for(sub, float(beta))
                            rec = build_calibration_record(stats[:B_SENS_CAL], stats[B_SENS_CAL:], obs)
                            ps = rec["ps_obs"]
                            rows.append(dict(
                                mask=mask, threshold=thn, beta=float(beta), sigma=float(sgrid),
                                sigma_multiplier=float(mult), mutation_scenario=mut["name"],
                                obs_mode=obs_mode, seed_sensitivity=seed,
                                B_cal=B_SENS_CAL, B_test=B_SENS_TEST,
                                p_omni=rec["p_omni"],
                                p_omni_mcse=float(math.sqrt(rec["p_omni"] * (1 - rec["p_omni"]) / (B_SENS_TEST + 1))),
                                calibrated_compatible=bool(rec["p_omni"] > 0.05),
                                original_compatible=bool(rec["original_compatible"]),
                                M_obs=rec["M_obs"], min_p_s=float(np.min(ps)),
                                driving_stat=CORE[int(np.argmin(ps))],
                                observed_slope_ols=float(obs[0]), observed_residual_sd_beta=float(obs[1]),
                                observed_log10_H_sd=float(obs[2]), observed_absolute_H_sd=float(obs[3]),
                                observed_upper_edge_T=float(obs[4])))
    return pd.DataFrame(rows)

def _custom_subset(data, mask, idx_list, mut):
    f = data["frames"][mask]
    full = f[f["high_1e9"]].sort_values("species").reset_index(drop=True)
    use = full.iloc[np.asarray(idx_list, int)].reset_index(drop=True)
    clades = use["clade"].astype(str).to_numpy()
    logmu = use["log10_mu_clade"].to_numpy(float) + shift_for_mut(clades, mut)
    X = use["X"].to_numpy(float); Y = use["Y"].to_numpy(float); H = use["H"].to_numpy(float)
    return dict(mask=mask, species=use["species"].astype(str).tolist(), clades=clades,
                X=X, Xc=X - data["X0"], Y_obs=Y, Y_adj_obs=Y - logmu, H_obs=H,
                logmu=logmu, obs_var=use["obs_var"].to_numpy(float), lower_h=data["lower_h"][mask])


def composite_adequacy(data, grid, cal_store, sigma_vals, subs):
    rows = []
    base = data["muts"][0]
    for gi, ((mask, thn), g0) in enumerate(grid.groupby(["mask", "threshold"], sort=True)):
        best = g0.sort_values(["p_omni", "beta", "sigma"], ascending=[False, True, True]).iloc[0]
        tb = float(best["beta"]); ts = _nearest_sigma(sigma_vals, float(best["sigma"]))
        max_obs = float(best["p_omni"])
        seed = int(SEED_COMP + 1000 * gi)
        rng = np.random.default_rng(seed)
        el, ec = paired_full_eps(data, B_COMP, ts, "zero", rng)
        efull = ec if mask == "current_paf_matched" else el
        idx = None if thn == "Nc>=1e9" else data["nested_idx"]
        sub = subs[(mask, thn)]
        Yadj, H = _build_sim_from_eps(data, sub, efull, idx, tb)
        maxp = np.zeros(B_COMP)
        for cb in BETA_GRID:
            stats = core_stats_matrix(Yadj, H, sub["X"], float(cb), sub["lower_h"])
            for sg in sigma_vals:
                rec = cal_store[(mask, thn, float(cb), float(sg))]
                _, _, pv, _ = apply_calibration_record(rec, stats)
                maxp = np.maximum(maxp, pv)
        p_comp = float((1.0 + np.sum(maxp <= max_obs)) / (B_COMP + 1.0))
        rows.append(dict(
            mask=mask, threshold=thn, best_beta=tb, best_sigma=ts, max_p_omni_observed=max_obs,
            n_val=B_COMP, seed_composite=seed,
            simulated_profile_max_q025=float(np.quantile(maxp, 0.025)),
            simulated_profile_max_q50=float(np.quantile(maxp, 0.5)),
            simulated_profile_max_q975=float(np.quantile(maxp, 0.975)),
            p_composite=p_comp,
            mcse_p_composite=float(math.sqrt(p_comp * (1 - p_comp) / (B_COMP + 1))),
            composite_rejected=bool(p_comp <= 0.05),
            composite_adequate=bool(p_comp > 0.05),
            note="parametric bootstrap profile over beta/sigma grid from best observed model; lower-tail p=P(profile_max_sim<=observed_max); reject composite adequacy if p_composite<=0.05 (protocol-tail correction recorded in stage3_protocol_amendment.json)"))
    return pd.DataFrame(rows)


def pattern_analysis(data, grid, cal_store, sigma_vals, subs):
    """Shared-cohort pattern scans: faithful Stage 2 original grid (conditional and observed-level nested
    calibration), exploratory supported-model sensitivity, and prespecified Stage 3 calibrated rule."""
    common = list(D["cohort_discrepancy"]["common_models"])
    exploratory_abs = [(0.025, 0.142699), (0.050, 0.125000), (0.075, 0.125000),
                       (0.075, 0.142699), (0.100, 0.100000), (0.100, 0.125000)]
    model_specs = [(float(b), float(m), "frozen_protocol_common_models") for b, m in common]
    model_specs += [(float(b), float(sig / data["sigma_ref"]), "exploratory_supported_model_sensitivity")
                    for b, sig in exploratory_abs]
    Bpat = int(D["cohort_discrepancy"]["B_pattern"]); seed0 = int(D["cohort_discrepancy"]["seed_pattern"])
    cohorts = {}; meta = {}
    for mi, (tb, smult, designation) in enumerate(model_specs):
        tb = float(tb); sigma = float(data["sigma_ref"] * float(smult))
        seed = int(seed0 + (1000 * mi if mi < len(common) else 0))
        rng = np.random.default_rng(seed); el, ec = paired_full_eps(data, Bpat, sigma, "zero", rng)
        meta[mi] = (tb, float(smult), sigma, seed, designation)
        for mask in ("legacy_primary", "current_paf_matched"):
            ef = ec if mask == "current_paf_matched" else el
            subf = subs[(mask, "Nc>=1e9")]
            a_full = float(np.mean(subf["Y_adj_obs"] - tb * subf["Xc"]))
            Yadjf = a_full + tb * subf["Xc"][None, :] + ef
            Yf = Yadjf + subf["logmu"][None, :]
            theta = 4.0 * np.power(10.0, Yf); Hf = theta / (1.0 + (4.0 / 3.0) * theta)
            cohorts[(mi, mask, "Nc>=1e9")] = (Yadjf, Hf, subf["X"], subf["lower_h"])
            cohorts[(mi, mask, "Nc>=1e10")] = (Yadjf[:, data["nested_idx"]], Hf[:, data["nested_idx"]],
                                                subf["X"][data["nested_idx"]], subf["lower_h"])
    st2d = json.loads((ROOT / "analysis/plateau_level_matched_stage2/stage2_design.json").read_text())
    s2_beta = [float(x) for x in st2d["model"]["beta_grid"]]
    vals = {}
    for x in list(st2d["model"]["sigma_grid"]["fixed_values"]) + [data["sigma_ref"]] + [
            float(k) * data["sigma_ref"] for k in st2d["model"]["sigma_grid"]["multipliers_of_sigma_ref"]]:
        vals.setdefault(round(float(x), 12), float(x))
    s2_sigma = [vals[k] for k in sorted(vals)]
    st2 = pd.read_csv(ROOT / "analysis/plateau_level_matched_stage2/stage2_model_compatibility.tsv", sep="\t")
    st2 = st2[(st2["mutation_scenario"] == "baseline") & (st2["obs_mode"] == "zero")].copy()
    qmap = {}
    for _, r in st2.iterrows():
        qmap[(str(r["mask"]), str(r["threshold"]), round(float(r["beta"]), 12), round(float(r["sigma"]), 12))] = (
            np.array([float(r[f"sim_{st}_q025"]) for st in CORE]),
            np.array([float(r[f"sim_{st}_q975"]) for st in CORE]))
    levels_by_mask = {}
    for mask in ("legacy_primary", "current_paf_matched"):
        mvals = [cohorts[(mi, mask, "Nc>=1e10")][0].mean(axis=1) for mi in range(len(common))]
        mvals.append(np.full(1, float(np.mean(subs[(mask, "Nc>=1e10")]["Y_adj_obs"]))))
        v = np.concatenate(mvals)
        levels_by_mask[mask] = np.linspace(float(v.min()) - 0.08, float(v.max()) + 0.08, 25)
    surfaces = {}
    for mask in ("legacy_primary", "current_paf_matched"):
        nl = levels_by_mask[mask]; sub = subs[(mask, "Nc>=1e10")]
        for si, sigma2 in enumerate(s2_sigma):
            rng = np.random.default_rng(int(s2.SEED_MAIN + 1000 * si))
            el, ec = s2._paired_noise(int(s2.B_MAIN), 9, float(sigma2), np.zeros(9), np.zeros(9), data["rho"], rng)
            ef = ec if mask == "current_paf_matched" else el
            eps = ef[:, data["nested_idx"]].copy(); eps -= eps.mean(axis=1, keepdims=True)
            X = sub["X"]; Xc = sub["Xc"]; Xc0 = Xc - Xc.mean(); lm = sub["logmu"]; lh = sub["lower_h"]
            for beta2 in s2_beta:
                qlo = np.empty((len(nl), 5)); qhi = np.empty_like(qlo)
                for li, mlev in enumerate(nl):
                    Yadj = float(mlev) + float(beta2) * Xc0[None, :] + eps; Y = Yadj + lm[None, :]
                    theta = 4.0 * np.power(10.0, Y); H = theta / (1.0 + (4.0 / 3.0) * theta)
                    st = core_stats_matrix(Yadj, H, X, float(beta2), lh)
                    qlo[li] = np.quantile(st, 0.025, axis=0); qhi[li] = np.quantile(st, 0.975, axis=0)
                surfaces[(mask, round(float(beta2), 12), round(float(sigma2), 12))] = (nl, qlo, qhi)
    rule_rows = []
    for rule in ("stage2_original_grid_conditional_nested_calibration",
                 "stage2_original_grid_observed_level_nested_calibration",
                 "stage3_calibrated_refined_grid"):
        for mi, (tb, smult, sigma, seed, designation) in meta.items():
            if rule == "stage3_calibrated_refined_grid" and designation != "frozen_protocol_common_models":
                continue
            any_full = {}; any_nest = {}; nfull = {}; nnest = {}
            for mask in ("legacy_primary", "current_paf_matched"):
                B = cohorts[(mi, mask, "Nc>=1e9")][0].shape[0]
                any_full[mask] = np.zeros(B, dtype=bool); any_nest[mask] = np.zeros(B, dtype=bool)
                nfull[mask] = np.zeros(B, int); nnest[mask] = np.zeros(B, int)
                if rule == "stage3_calibrated_refined_grid":
                    Yadj, H, X, lh = cohorts[(mi, mask, "Nc>=1e9")]
                    for cb in BETA_GRID:
                        stats = core_stats_matrix(Yadj, H, X, float(cb), lh)
                        for sg in sigma_vals:
                            rec = cal_store[(mask, "Nc>=1e9", float(cb), float(sg))]
                            ps = np.empty((B, 5))
                            for j in range(5):
                                ps[:, j], _ = empirical_p_two(rec["sorted_cal"][j], stats[:, j])
                            M = ps.min(axis=1)
                            pv = (1 + np.searchsorted(rec["test_M_sorted"], M, side="right")) / (len(rec["test_M_sorted"]) + 1)
                            ok = pv > 0.05
                            any_full[mask] |= ok; nfull[mask] += ok.astype(int)
                    any_nest[mask] = np.zeros(B, dtype=bool); nnest[mask] = np.zeros(B, dtype=int)
                else:
                    for thn in ("Nc>=1e9", "Nc>=1e10"):
                        Yadj, H, X, lh = cohorts[(mi, mask, thn)]
                        m_vec = Yadj.mean(axis=1)
                        for cb in s2_beta:
                            stats = core_stats_matrix(Yadj, H, X, float(cb), lh)
                            for sg in s2_sigma:
                                if thn == "Nc>=1e9" or rule.endswith("observed_level_nested_calibration"):
                                    qlo, qhi = qmap[(mask, thn, round(float(cb), 12), round(float(sg), 12))]
                                    lo2 = np.broadcast_to(qlo[None, :], (B, 5)); hi2 = np.broadcast_to(qhi[None, :], (B, 5))
                                else:
                                    lv, qlo_t, qhi_t = surfaces[(mask, round(float(cb), 12), round(float(sg), 12))]
                                    lo2 = np.empty((B, 5)); hi2 = np.empty((B, 5))
                                    for j in range(5):
                                        lo2[:, j] = np.interp(m_vec, lv, qlo_t[:, j], left=qlo_t[0, j], right=qlo_t[-1, j])
                                        hi2[:, j] = np.interp(m_vec, lv, qhi_t[:, j], left=qhi_t[0, j], right=qhi_t[-1, j])
                                ok = np.all((stats >= lo2) & (stats <= hi2), axis=1)
                                if thn == "Nc>=1e9":
                                    any_full[mask] |= ok; nfull[mask] += ok.astype(int)
                                else:
                                    any_nest[mask] |= ok; nnest[mask] += ok.astype(int)
            for mask in ("legacy_primary", "current_paf_matched"):
                if rule == "stage3_calibrated_refined_grid":
                    assert not np.any(~any_full[mask]), "calibrated full cohort unexpectedly empty"
                    f = 0.0; mean_n = np.nan
                    note = "prespecified calibrated-rule comparison: full cohort never empty in 500 draws; nested scan moot, pattern=0"
                else:
                    pat = (~any_full[mask]) & any_nest[mask]
                    f = float(np.mean(pat)); mean_n = float(np.mean(nnest[mask]))
                    if rule == "stage2_original_grid_observed_level_nested_calibration":
                        note = "shared nine-species paired-mask cohort; exact subset slices; Stage 2 original rule uses Stage 2 grid with observed-level nested calibration audit replay"
                    else:
                        note = "shared nine-species paired-mask cohort; exact subset slices; Stage 2 original rule uses Stage 2 grid and conditional nested calibration"
                mf = float(np.mean(nfull[mask]))
                nn_float = float(np.mean(nnest[mask])) if rule != "stage3_calibrated_refined_grid" else np.nan
                rule_rows.append(dict(
                    rule=rule, designation=designation, true_beta=tb, true_sigma_multiplier=smult,
                    true_sigma=sigma, mask=mask, n_reps=Bpat, seed_pattern=seed,
                    freq_pattern=float(f), mcse_pattern=float(math.sqrt(f * (1 - f) / Bpat)),
                    mean_full_compatible_pairs=mf, mean_nested_compatible_pairs=mean_n,
                    mean_full_legacy=(mf if mask == "legacy_primary" else np.nan),
                    mean_full_current=(mf if mask == "current_paf_matched" else np.nan),
                    mean_nested_legacy=(nn_float if mask == "legacy_primary" else np.nan),
                    mean_nested_current=(nn_float if mask == "current_paf_matched" else np.nan),
                    n_full_empty=int(np.sum(~any_full[mask])), note=note))
            if rule == "stage3_calibrated_refined_grid":
                assert not np.any(~any_full["legacy_primary"]) and not np.any(~any_full["current_paf_matched"])
                fb = 0.0
                n_empty = int(np.sum((~any_full["legacy_primary"]) & (~any_full["current_paf_matched"])))
                mean_n_b = np.nan
                note_b = "prespecified calibrated-rule both-mask conjunction: full cohort never empty in either mask; pattern=0"
            else:
                pat_b = (~any_full["legacy_primary"]) & any_nest["legacy_primary"] & (~any_full["current_paf_matched"]) & any_nest["current_paf_matched"]
                fb = float(np.mean(pat_b))
                n_empty = int(np.sum((~any_full["legacy_primary"]) & (~any_full["current_paf_matched"])))
                mean_n_b = 0.5 * (float(np.mean(nnest["legacy_primary"])) + float(np.mean(nnest["current_paf_matched"])))
                if rule == "stage2_original_grid_observed_level_nested_calibration":
                    note_b = "both-mask conjunction of full-empty/nested-nonempty pattern with observed-level nested calibration audit replay; means are averages across masks"
                else:
                    note_b = "both-mask conjunction of full-empty/nested-nonempty pattern with conditional nested calibration; means are averages across masks"
            mf_leg = float(np.mean(nfull["legacy_primary"])); mf_cur = float(np.mean(nfull["current_paf_matched"]))
            rule_rows.append(dict(
                rule=rule, designation=designation, true_beta=tb, true_sigma_multiplier=smult,
                true_sigma=sigma, mask="both_masks_conjunction", n_reps=Bpat, seed_pattern=seed,
                freq_pattern=fb, mcse_pattern=float(math.sqrt(fb * (1 - fb) / Bpat)),
                mean_full_compatible_pairs=0.5 * (mf_leg + mf_cur),
                mean_nested_compatible_pairs=mean_n_b,
                mean_full_legacy=mf_leg, mean_full_current=mf_cur,
                mean_nested_legacy=(float(np.mean(nnest["legacy_primary"])) if rule != "stage3_calibrated_refined_grid" else np.nan),
                mean_nested_current=(float(np.mean(nnest["current_paf_matched"])) if rule != "stage3_calibrated_refined_grid" else np.nan),
                n_full_empty=n_empty, note=note_b))
    return pd.DataFrame(rule_rows)

def grid_rule_decomposition(grid, sigma_ref):
    st2d = json.loads((ROOT / "analysis/plateau_level_matched_stage2/stage2_design.json").read_text())
    s2_beta = [float(x) for x in st2d["model"]["beta_grid"]]
    vals = {}
    for x in list(st2d["model"]["sigma_grid"]["fixed_values"]) + [sigma_ref] + [
            float(k) * sigma_ref for k in st2d["model"]["sigma_grid"]["multipliers_of_sigma_ref"]]:
        vals.setdefault(round(float(x), 12), float(x))
    s2_sigma = [vals[k] for k in sorted(vals)]
    rows = []
    for mask in ("legacy_primary", "current_paf_matched"):
        for thn in ("Nc>=1e9", "Nc>=1e10"):
            g = grid[(grid["mask"] == mask) & (grid["threshold"] == thn)]
            for gname, gg in (("stage3_refined_grid", g),
                              ("stage2_grid_subset", g[g["beta"].isin([round(b, 12) for b in s2_beta]) &
                                                        g["sigma"].map(lambda z: any(abs(float(z) - s2s) < 1e-8 for s2s in s2_sigma))])):
                for scname, ss in (("free_scatter", gg),
                                   ("fixed_sigma_ref", gg[np.isclose(gg["sigma"], sigma_ref, atol=1e-9)])):
                    rows.append(dict(mask=mask, threshold=thn, grid=gname, scatter=scname,
                                     n_pairs=len(ss),
                                     n_original_compatible=int(ss["original_compatible"].sum()),
                                     n_calibrated_compatible=int(ss["calibrated_compatible"].sum()),
                                     max_p_omni=float(ss["p_omni"].max()) if len(ss) else np.nan,
                                     note="decomposition isolating Stage 2 vs refined grid and original vs calibrated rule; no causal attribution"))
    # Stage 2 original output baseline/zero joint compatible counts for comparison
    st2 = pd.read_csv(ROOT / "analysis/plateau_level_matched_stage2/stage2_model_compatibility.tsv", sep="\t")
    st2 = st2[(st2["mutation_scenario"] == "baseline") & (st2["obs_mode"] == "zero")]
    for mask in ("legacy_primary", "current_paf_matched"):
        for thn in ("Nc>=1e9", "Nc>=1e10"):
            gg = st2[(st2["mask"] == mask) & (st2["threshold"] == thn)]
            rows.append(dict(mask=mask, threshold=thn, grid="stage2_published_grid", scatter="free_scatter",
                             n_pairs=len(gg), n_original_compatible=int(gg["joint_compatible"].sum()),
                             n_calibrated_compatible=np.nan, max_p_omni=np.nan,
                             note="Stage 2 published baseline/zero original-rule compatible pairs on its 9x14 grid"))
    return pd.DataFrame(rows)


def baseline_repeat_table(grid, sens):
    s = sens[(sens["mutation_scenario"] == "baseline") & (sens["obs_mode"] == "zero") &
             np.isclose(sens["sigma_multiplier"], 1.0)]
    g = grid.copy()
    rows = []
    for _, r in s.iterrows():
        gg = g[(g["mask"] == r["mask"]) & (g["threshold"] == r["threshold"]) &
               np.isclose(g["beta"], r["beta"]) & np.isclose(g["sigma"], r["sigma"])]
        if len(gg) == 0:
            continue
        rp = gg.iloc[0]
        rows.append(dict(mask=r["mask"], threshold=r["threshold"], beta=float(r["beta"]), sigma=float(r["sigma"]),
                         p_omni_primary=float(rp["p_omni"]), p_omni_sensitivity_repeat=float(r["p_omni"]),
                         compatible_primary=bool(rp["calibrated_compatible"]),
                         compatible_sensitivity_repeat=bool(r["calibrated_compatible"]),
                         decision_changed=bool(bool(rp["calibrated_compatible"]) != bool(r["calibrated_compatible"])),
                         delta_p_omni=float(r["p_omni"] - rp["p_omni"]),
                         B_primary_cal=int(rp["B_cal"]), B_primary_test=int(rp["B_test"]),
                         B_sensitivity_cal=int(r["B_cal"]), B_sensitivity_test=int(r["B_test"]),
                         note="baseline repeat with independent sensitivity budget; documents Monte Carlo boundary sensitivity"))
    return pd.DataFrame(rows)


def census_sensitivity_analysis(data, grid, sigma_vals, subs):
    """Paired census-interval endpoint calibration sensitivity and paired log-uniform observed-stat uncertainty."""
    rows = []
    inter = data["inter_map"]; sr = data["sigma_ref"]
    base = data["muts"][0]
    B_C = 2000; B_T = 2000
    # best model per group plus reference beta=0,sigma_ref
    best_by = {}
    for (mask, thn), g in grid.groupby(["mask", "threshold"], sort=True):
        best = g.sort_values(["p_omni", "beta", "sigma"], ascending=[False, True, True]).iloc[0]
        cands = [(float(best["beta"]), _nearest_sigma(sigma_vals, float(best["sigma"])))]
        ref = (0.0, _nearest_sigma(sigma_vals, sr))
        if all(abs(a[0] - ref[0]) > 1e-12 or abs(a[1] - ref[1]) > 1e-12 for a in cands):
            cands.append(ref)
        best_by[(mask, thn)] = cands
    def product_sub(mask, thn, scenario):
        idx = None if thn == "Nc>=1e9" else data["nested_idx"]
        sub = subset_data(data, mask, idx, base)
        species = sub["species"]
        X = sub["X"].copy()
        for i, sp in enumerate(species):
            if sp in inter:
                lo, hi = inter[sp]
                if scenario == "low_endpoint":
                    nc = lo
                elif scenario == "high_endpoint":
                    nc = hi
                elif scenario == "log_midpoint":
                    nc = math.sqrt(lo * hi)
                else:
                    continue
                X[i] = math.log10(nc)
        sub = dict(sub)
        sub["X"] = X; sub["Xc"] = X - data["X0"]
        return sub, "|".join(sp for sp in species if sp in inter)
    # unique candidate models across groups; noise generated at each candidate's stated sigma
    unique_cands = sorted(set((float(b), float(sg)) for c in best_by.values() for b, sg in c))
    for sci, scenario in enumerate(("point", "low_endpoint", "high_endpoint", "log_midpoint")):
        for ci, (beta, sigma) in enumerate(unique_cands):
            seed_noise = int(SEED_CENSUS)
            rng = np.random.default_rng(seed_noise)
            el, ec = paired_full_eps(data, B_C + B_T, float(sigma), "zero", rng)
            for (mask, thn), cands in best_by.items():
                if not any(abs(beta - b) <= 1e-12 and abs(sigma - sg) <= 1e-12 for b, sg in cands):
                    continue
                sub, ivs = product_sub(mask, thn, scenario)
                idx = None if thn == "Nc>=1e9" else data["nested_idx"]
                ef = ec if mask == "current_paf_matched" else el
                e = (ef[:, data["nested_idx"]] if idx is not None else ef).copy()
                Yadj, H = _build_sim_from_eps(data, sub, ef, idx, beta)
                stats = core_stats_matrix(Yadj, H, sub["X"], beta, sub["lower_h"])
                obs = observed_stats_for(sub, beta)
                rec = build_calibration_record(stats[:B_C], stats[B_C:], obs)
                rows.append(dict(mask=mask, threshold=thn, scenario=scenario,
                                 candidate_beta=float(beta), candidate_sigma=float(sigma),
                                 n_interval_species=len(ivs.split("|")) if ivs else 0,
                                 interval_species=ivs, census_draw_seed=seed_noise,
                                 census_draw_digest="", B_cal=B_C, B_test=B_T,
                                 p_omni=rec["p_omni"], calibrated_compatible=bool(rec["p_omni"] > 0.05),
                                 original_compatible=bool(rec["original_compatible"]),
                                 observed_slope_ols=float(obs[0]), observed_residual_sd_beta=float(obs[1]),
                                 observed_log10_H_sd=float(obs[2]), observed_absolute_H_sd=float(obs[3]),
                                 observed_upper_edge_T=float(obs[4]),
                                 note="paired census interval endpoint calibration sensitivity; noise generated at candidate sigma; exploratory, not causal census correction"))
    # paired log-uniform census draws shared across masks/thresholds for observed-stat uncertainty
    Bdraw = 1000
    seed_draw = int(SEED_CENSUS + 9000)
    rng = np.random.default_rng(seed_draw)
    # common interval species order
    iv_all = sorted(set(inter.keys()) & set(data["full_species"]))
    draws = rng.uniform(0, 1, (Bdraw, len(iv_all)))
    nc_draw = 10.0 ** (np.log10(np.array([inter[sp][0] for sp in iv_all]))[None, :] +
                       draws * (np.log10(np.array([inter[sp][1] for sp in iv_all])) -
                                np.log10(np.array([inter[sp][0] for sp in iv_all])))[None, :])
    digest = hashlib.sha256(np.ascontiguousarray(nc_draw).tobytes()).hexdigest()
    for (mask, thn) in best_by:
        idx = None if thn == "Nc>=1e9" else data["nested_idx"]
        sub = subset_data(data, mask, idx, base)
        species = sub["species"]; Xbase = sub["X"].copy(); Y = sub["Y_adj_obs"]; H = sub["H_obs"]
        iv_pos = {sp: j for j, sp in enumerate(iv_all)}
        slope_vals = []; resid_vals = []
        for bi in range(Bdraw):
            X = Xbase.copy()
            for ii, sp in enumerate(species):
                if sp in iv_pos:
                    X[ii] = math.log10(nc_draw[bi, iv_pos[sp]])
            st = s2.ols_stats(Y, X, 0.0, data["X0"])
            slope_vals.append(st["slope"]); resid_vals.append(st["residual_sd"])
        ed = s2.edge_stats(H, sub["lower_h"])
        rows.append(dict(mask=mask, threshold=thn, scenario="paired_loguniform_draws",
                         candidate_beta=0.0, candidate_sigma=float(sr),
                         n_interval_species=len(iv_all), interval_species="|".join(iv_all),
                         census_draw_seed=seed_draw, census_draw_digest=digest,
                         B_cal=np.nan, B_test=np.nan, p_omni=np.nan, calibrated_compatible=np.nan,
                         original_compatible=np.nan,
                         observed_slope_ols=float(np.median(slope_vals)),
                         slope_q025=float(np.quantile(slope_vals, 0.025)),
                         slope_q975=float(np.quantile(slope_vals, 0.975)),
                         observed_residual_sd_beta=float(np.median(resid_vals)),
                         residual_sd_q025=float(np.quantile(resid_vals, 0.025)),
                         residual_sd_q975=float(np.quantile(resid_vals, 0.975)),
                         observed_log10_H_sd=float(np.std(np.log10(H), ddof=1)),
                         observed_absolute_H_sd=float(np.std(H, ddof=1)),
                         observed_upper_edge_T=float(ed["upper_edge_T"]),
                         note="paired log-uniform census draws shared across masks/thresholds; observed-stat uncertainty only, not recalibrated p_omni"))
    return pd.DataFrame(rows)

def contrast_analysis(data, subs):
    rows = []
    sr = data["sigma_ref"]
    for mi, mult in enumerate(CONTRAST_MULTIPLIERS):
        sigma = float(sr * mult)
        seed = int(SEED_CONTRAST + 1000 * mi)
        rng = np.random.default_rng(seed)
        el, ec = paired_full_eps(data, B_CONTRAST, sigma, "zero", rng)
        for mask in ("legacy_primary", "current_paf_matched"):
            efull = ec if mask == "current_paf_matched" else el
            subf = subs[(mask, "Nc>=1e9")]; subn = subs[(mask, "Nc>=1e10")]
            obs_f = observed_stats_for(subf, 0.0)[0]; obs_n = observed_stats_for(subn, 0.0)[0]
            c_obs = float(obs_f - obs_n)
            xf = subf["X"]; xb = xf.mean(); sxxf = float(np.sum((xf - xb) ** 2))
            xn = subn["X"]; xbn = xn.mean(); sxxn = float(np.sum((xn - xbn) ** 2))
            slope_f = (efull @ (xf - xb)) / sxxf
            ii = data["nested_idx"]
            slope_n = (efull[:, ii] @ (xn - xbn)) / sxxn
            c_sim = slope_f - slope_n
            q025, q975 = np.quantile(c_sim, [0.025, 0.975])
            lo = (1.0 + np.sum(c_sim <= c_obs)) / (B_CONTRAST + 1.0)
            hi = (1.0 + np.sum(c_sim >= c_obs)) / (B_CONTRAST + 1.0)
            tail = min(lo, hi)
            p2 = min(1.0, 2.0 * tail)
            mcse_p2 = min(1.0, 2.0 * math.sqrt(max(tail * (1.0 - tail), 0.0) / (B_CONTRAST + 1.0)))
            rows.append(dict(
                mask=mask, sigma_multiplier=float(mult), sigma=float(sigma), seed_contrast=seed,
                B_contrast=B_CONTRAST, observed_contrast=c_obs,
                null_mean=float(np.mean(c_sim)), null_sd=float(np.std(c_sim, ddof=1)),
                null_q025=float(q025), null_q975=float(q975),
                p_low=float(lo), p_high=float(hi), p_two=float(p2),
                mcse_p_two=float(mcse_p2),
                note="direct cohort contrast slope(full Nc>=1e9)-slope(nested Nc>=1e10); paired shared-cohort null; two-sided MCSE via tail delta and 2x factor"))
    return pd.DataFrame(rows)

def loo_analysis(data, grid, cal_store, sigma_vals, subs):
    rows = []
    sr = data["sigma_ref"]; sg_ref = _nearest_sigma(sigma_vals, sr)
    base = data["muts"][0]
    full_all = data["full_species"]
    nested_idx = data["nested_idx"].tolist()
    deletion_sets = []
    for k, sp in enumerate(full_all):
        keep = [i for i in range(len(full_all)) if i != k]
        deletion_sets.append(("Nc>=1e9", sp, keep))
    for kk, pos in enumerate(nested_idx):
        sp = full_all[pos]
        keep = [i for i in nested_idx if i != pos]
        deletion_sets.append(("Nc>=1e10", sp, keep))
    for di, (thn, omitted, keep) in enumerate(deletion_sets):
        seed = int(SEED_LOO + 1000 * di)
        rng = np.random.default_rng(seed)
        el, ec = paired_full_eps(data, B_LOO_CAL + B_LOO_TEST, sr, "zero", rng)
        for mask in ("legacy_primary", "current_paf_matched"):
            efull = ec if mask == "current_paf_matched" else el
            sub = _custom_subset(data, mask, keep, base)
            for cb in D["leave_one_out"]["candidate_models"]:
                beta = float(cb[0]); sigma_mult = float(cb[1])
                sg = _nearest_sigma(sigma_vals, sr * sigma_mult)
                eps = efull[:, np.asarray(keep, int)].copy(); eps -= eps.mean(axis=1, keepdims=True)
                Xc = sub["Xc"]
                a_sim = float(np.mean(sub["Y_adj_obs"] - beta * Xc))
                Yadj = a_sim + beta * Xc[None, :] + eps
                Ysim = Yadj + sub["logmu"][None, :]
                theta = 4.0 * np.power(10.0, Ysim)
                H = theta / (1.0 + (4.0 / 3.0) * theta)
                stats = core_stats_matrix(Yadj, H, sub["X"], beta, sub["lower_h"])
                obs = observed_stats_for(sub, beta)
                rec = build_calibration_record(stats[:B_LOO_CAL], stats[B_LOO_CAL:], obs)
                base_rec = cal_store[(mask, thn, beta, sg)]
                base_p = float(base_rec["p_omni"]); p = float(rec["p_omni"])
                ps = rec["ps_obs"]; bps = base_rec["ps_obs"]
                rr = dict(
                    mask=mask, threshold=thn, omitted_species=omitted, candidate_beta=beta,
                    sigma=float(sg), sigma_multiplier=sigma_mult,
                    n_remaining=len(keep), seed_loo=seed,
                    B_loo_cal=B_LOO_CAL, B_loo_test=B_LOO_TEST,
                    p_omni=p,
                    p_omni_mcse=float(math.sqrt(p * (1 - p) / (B_LOO_TEST + 1))),
                    p_omni_baseline=base_p,
                    delta_p_omni=float(p - base_p),
                    calibrated_compatible=bool(p > 0.05),
                    baseline_calibrated_compatible=bool(base_p > 0.05),
                    compatibility_flip=bool((p > 0.05) != (base_p > 0.05)),
                    original_compatible=bool(rec["original_compatible"]),
                    min_p_stat=CORE[int(np.argmin(ps))], min_p_value=float(np.min(ps)),
                    baseline_min_p_stat=CORE[int(np.argmin(bps))], baseline_min_p_value=float(np.min(bps)),
                    note="leave-one-species-out fixed-candidate influence only (beta=0 or 1 at sigma_ref); compatibility regions were not rescanned; component contributions/deltas")
                for j, st in enumerate(CORE):
                    if st == "slope_ols": stn = "slope_ols"
                    elif st == "residual_sd_beta": stn = "residual_sd_beta"
                    elif st == "log10_H_sd": stn = "log10_H_sd"
                    elif st == "absolute_H_sd": stn = "absolute_H_sd"
                    else: stn = "upper_edge_T"
                    rr[f"p_two_{st}"] = float(ps[j])
                    rr[f"baseline_p_two_{st}"] = float(bps[j])
                    rr[f"delta_p_two_{st}"] = float(ps[j] - bps[j])
                rows.append(rr)
    return pd.DataFrame(rows)


def phylogeny_analysis(data):
    rows = []
    for mask in ("legacy_primary", "current_paf_matched"):
        sub = data["frames"][mask][data["frames"][mask]["high_1e9"]].sort_values("species")
        for _, r in sub.iterrows():
            rows.append(dict(mask=mask, key=r["key"], species=r["species"], X=float(r["X"]),
                             Y_adj=float(r["Y_adj"]), clade=r["clade"]))
    ip = OUT / "stage3_phylogeny_input.tsv"
    pd.DataFrame(rows).to_csv(ip, sep="\t", index=False)
    rscript = OUT / "phylo_sensitivity_stage3.R"
    rscript.write_text('''#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ape)})
args <- commandArgs(trailingOnly=TRUE)
d <- read.delim(args[1], sep="\\t", stringsAsFactors=FALSE)
tree <- read.tree(args[2])
out <- list()
for (m in unique(d$mask)) {
 dm <- d[d$mask==m, , drop=FALSE]; dm <- dm[dm$key %in% tree$tip.label, , drop=FALSE]
 dm <- dm[!duplicated(dm$key), , drop=FALSE]
 htr <- keep.tip(tree, dm$key); dm <- dm[match(htr$tip.label, dm$key), , drop=FALSE]
 x <- dm$X; names(x) <- dm$key; y <- dm$Y_adj; names(y) <- dm$key
 px <- pic(x, htr); py <- pic(y, htr); fit <- lm(py ~ px - 1); sm <- summary(fit)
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
    outp = OUT / "stage3_phylogeny_sensitivity.tsv"
    tree = ROOT / "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
    subprocess.check_call(["Rscript", str(rscript), str(ip), str(tree), str(outp)],
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return pd.read_csv(outp, sep="\t")


def dependence_aware_summary(grid, sigma_ref):
    cols = [("legacy_primary", "Nc>=1e9"), ("legacy_primary", "Nc>=1e10"),
            ("current_paf_matched", "Nc>=1e9"), ("current_paf_matched", "Nc>=1e10")]
    piv = grid.pivot_table(index=["beta", "sigma"], columns=["mask", "threshold"], values="p_omni")
    rows = []
    for (beta, sigma), r in piv.iterrows():
        vals = [float(r[c]) for c in cols]
        n_rej = int(sum(v <= 0.05 for v in vals)); n_comp = int(sum(v > 0.05 for v in vals))
        cls = "all_four_reject" if n_rej == 4 else ("all_four_compatible" if n_comp == 4 else "mixed")
        rows.append(dict(beta=float(beta), sigma=float(sigma),
                         p_legacy_full=vals[0], p_legacy_nested=vals[1],
                         p_current_full=vals[2], p_current_nested=vals[3],
                         n_reject=n_rej, n_compatible=n_comp, dependence_class=cls,
                         sigma_ref=float(sigma_ref),
                         note="four-member dependence-aware classification; no multiplication of p-values or independent-replication assumption"))
    return pd.DataFrame(rows)

def main():
    data = load_all()
    sigma_vals = sigma_grid(data["sigma_ref"])
    grid, cal_store, sigma_vals, subs = calibration_grid(data)
    # patch in sensitivity sigma multipliers list if absent from design direct contrast: use frozen default list
    # Write outputs
    grid.to_csv(OUT / "stage3_omnibus_grid.tsv", sep="\t", index=False)
    fixed = fixed_reference_table(grid, data["sigma_ref"])
    fixed.to_csv(OUT / "stage3_fixed_reference.tsv", sep="\t", index=False)
    free_long, free_sum = free_scatter_table(grid, data["sigma_ref"])
    free_long.to_csv(OUT / "stage3_free_scatter.tsv", sep="\t", index=False)
    free_sum.to_csv(OUT / "stage3_free_scatter_summary.tsv", sep="\t", index=False)
    contrib = contributions_table(grid, data["sigma_ref"])
    contrib.to_csv(OUT / "stage3_stat_contributions.tsv", sep="\t", index=False)
    dep = dependence_aware_summary(grid, data["sigma_ref"])
    dep.to_csv(OUT / "stage3_dependence_aware_summary.tsv", sep="\t", index=False)
    decomp = grid_rule_decomposition(grid, data["sigma_ref"])
    decomp.to_csv(OUT / "stage3_grid_rule_decomposition.tsv", sep="\t", index=False)
    cens = census_sensitivity_analysis(data, grid, sigma_vals, subs)
    cens.to_csv(OUT / "stage3_census_sensitivity.tsv", sep="\t", index=False)
    # validation and sensitivities
    val, ov = validation_analysis(data, grid, cal_store, sigma_vals, subs)
    val.to_csv(OUT / "stage3_calibration_validation.tsv", sep="\t", index=False)
    ov.to_csv(OUT / "stage3_original_vs_calibrated.tsv", sep="\t", index=False)
    sens = sensitivity_analysis(data, sigma_vals)
    sens.to_csv(OUT / "stage3_sensitivity_omnibus.tsv", sep="\t", index=False)
    base_rep = baseline_repeat_table(grid, sens)
    base_rep.to_csv(OUT / "stage3_baseline_repeat.tsv", sep="\t", index=False)
    comp = composite_adequacy(data, grid, cal_store, sigma_vals, subs)
    comp.to_csv(OUT / "stage3_composite_adequacy.tsv", sep="\t", index=False)
    pat = pattern_analysis(data, grid, cal_store, sigma_vals, subs)
    pat.to_csv(OUT / "stage3_cohort_discrepancy.tsv", sep="\t", index=False)
    con = contrast_analysis(data, subs)
    con.to_csv(OUT / "stage3_cohort_contrast.tsv", sep="\t", index=False)
    loo = loo_analysis(data, grid, cal_store, sigma_vals, subs)
    loo.to_csv(OUT / "stage3_influence_loo.tsv", sep="\t", index=False)
    phy = phylogeny_analysis(data)
    phy.to_csv(OUT / "stage3_phylogeny_sensitivity.tsv", sep="\t", index=False)
    # diagnostics
    size_rows = val[val["purpose"] == "size"].copy()
    size_rows["size_tolerance_pass"] = size_rows["rejection_rate_calibrated"].map(
        lambda x: bool(abs(float(x) - 0.05) <= float(D["validation"]["size_tolerance_abs"])))
    size_pass = bool(size_rows["size_tolerance_pass"].all()) if len(size_rows) else False
    diag = []
    for (mask, th), g in grid.groupby(["mask", "threshold"], sort=True):
        diag.append(dict(
            mask=mask, threshold=th, n_grid_rows=len(g),
            n_calibrated_compatible=int(g["calibrated_compatible"].sum()),
            n_original_compatible=int(g["original_compatible"].sum()),
            max_p_omni=float(g["p_omni"].max()),
            min_p_omni=float(g["p_omni"].min()),
            max_p_omni_mcse=float(g["p_omni_mcse"].max()),
            note="Stage 3 primary calibrated omnibus grid diagnostics"))
    diagdf = pd.DataFrame(diag)
    diagdf.to_csv(OUT / "stage3_simulation_diagnostics.tsv", sep="\t", index=False)
    vj = dict(
        stage=3, base_stage2_commit="52d2cc3", design="stage3_design.json",
        n_primary_grid_rows=len(grid), n_sigma_values=len(sigma_vals),
        sigma_ref=float(data["sigma_ref"]), rho_mask=float(data["rho"]), X0=float(data["X0"]),
        n_validation_rows=len(val), n_sensitivity_rows=len(sens),
        n_pattern_rows=len(pat), n_loo_rows=len(loo),
        size_tolerance_pass=size_pass,
        passes=dict(
            primary_grid=bool(len(grid) > 0 and grid["p_omni"].notna().all()),
            fixed_reference=bool(len(fixed) == 4),
            free_scatter=bool(len(free_sum) == 4),
            contributions=bool(len(contrib) > 0),
            dependence_aware=bool(len(dep) == len(BETA_GRID) * len(sigma_vals)),
            grid_rule_decomposition=bool(len(decomp) > 0),
            census_sensitivity=bool(len(cens) > 0),
            baseline_repeat=bool(len(base_rep) > 0),
            validation=bool(len(val) > 0 and val["rejection_rate_calibrated"].notna().all()),
            sensitivity=bool(len(sens) > 0 and sens["p_omni"].notna().all()),
            composite=bool(len(comp) == 4 and comp["p_composite"].notna().all()),
            cohort_discrepancy=bool(len(pat) > 0),
            cohort_contrast=bool(len(con) > 0),
            influence_loo=bool(len(loo) > 0),
            phylogeny=bool(len(phy) == 2),
        ))
    (OUT / "stage3_validation.json").write_text(json.dumps(vj, indent=2))
    print(json.dumps(vj, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
