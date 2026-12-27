#!/usr/bin/env python3
"""Independent reproducible checks for Stage 2 level-matched analysis."""
from __future__ import annotations
import hashlib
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
import plateau_target as s1  # noqa: E402
import plateau_effective_sampling as s1e  # noqa: E402

DESIGN = json.loads((OUT / "stage2_design.json").read_text())
BETA_GRID = tuple(float(x) for x in DESIGN["model"]["beta_grid"])
CORE_STATS = tuple(DESIGN["compatibility_decision_rules"]["core_statistics"])


def _close(a, b, rtol=1e-9, atol=1e-12):
    return abs(float(a) - float(b)) <= max(atol, rtol * abs(float(b)))


def _ols(y, x, beta, x0):
    x = np.asarray(x, float); y = np.asarray(y, float)
    xb, yb = x.mean(), y.mean(); sxx = float(np.sum((x - xb) ** 2))
    slope = float(np.sum((x - xb) * (y - yb)) / sxx) if sxx > 0 else np.nan
    intercept = yb - slope * xb
    resid = y - (intercept + slope * x)
    sse = float(np.sum(resid ** 2)); n = len(y)
    se = float(np.sqrt(sse / max(n - 2, 1) / sxx)) if sxx > 0 and n > 2 else np.nan
    r2 = float(1.0 - sse / np.sum((y - yb) ** 2)) if np.sum((y - yb) ** 2) > 0 else np.nan
    a_b = float(np.mean(y - beta * (x - x0)))
    r_b = y - (a_b + beta * (x - x0))
    return dict(slope=slope, se=se, intercept=intercept, r2=r2, a_beta=a_b,
                residual_sd=float(np.std(r_b, ddof=1)) if n > 1 else np.nan)


def _edge(h, lo):
    h = np.asarray(h, float); lo = np.asarray(lo, float)
    shift = float(h.mean() - lo.mean())
    upper_ref = float(lo.max() + shift); lower_ref = float(lo.min() + shift)
    short = float(1.0 - h.max() / upper_ref)
    elev = float(h.min() / lower_ref - 1.0)
    T = float(min(short, elev))
    rr = float((h.max() - h.min()) / (upper_ref - lower_ref))
    return short, elev, T, rr, upper_ref, lower_ref


def _paired_noise_checks(b, n, sigma, obs_leg, obs_cur, rho, rng):
    zc = rng.standard_normal((b, n)); zl = rng.standard_normal((b, n)); zcur = rng.standard_normal((b, n))
    r = float(np.clip(rho, 0, 1)); sg = max(0.0, float(sigma))
    el = sg * (math.sqrt(r) * zc + math.sqrt(1 - r) * zl)
    ec = sg * (math.sqrt(r) * zc + math.sqrt(1 - r) * zcur)
    if np.any(np.asarray(obs_leg) > 0):
        el = el + rng.standard_normal((b, n)) * np.sqrt(np.asarray(obs_leg, float))[None, :]
    if np.any(np.asarray(obs_cur) > 0):
        ec = ec + rng.standard_normal((b, n)) * np.sqrt(np.asarray(obs_cur, float))[None, :]
    el -= el.mean(axis=1, keepdims=True); ec -= ec.mean(axis=1, keepdims=True)
    return el, ec


def _qstats_checks(sim, obs, B):
    sim = np.asarray(sim, float); n = len(sim)
    q025, q50, q975 = np.nanquantile(sim, [0.025, 0.5, 0.975])
    lo = (1.0 + np.sum(sim <= obs)) / (n + 1.0); hi = (1.0 + np.sum(sim >= obs)) / (n + 1.0)
    tail = min(lo, hi); p2 = min(1.0, 2.0 * tail)
    mcse_tail = math.sqrt(max(tail * (1 - tail), 0) / (n + 1.0))
    def qmc(p):
        plo = max(0.001, p - 0.0125); phi = min(0.999, p + 0.0125)
        ql, qh = np.nanquantile(sim, [plo, phi])
        if not (np.isfinite(ql) and np.isfinite(qh)) or qh <= ql: return np.nan
        return math.sqrt(p * (1 - p) / (n + 1.0)) / ((phi - plo) / (qh - ql))
    return dict(q025=float(q025), q50=float(q50), q975=float(q975),
                q025_mcse=qmc(0.025), q975_mcse=qmc(0.975),
                p_low=float(lo), p_high=float(hi), p_two=float(p2),
                inside95=bool(q025 <= obs <= q975),
                mcse_p_two=float(min(1.0, 2.0 * mcse_tail)))


def _replay_and_verify(frames, comp, val, X0, sigmas, muts, rho_mask, lower_h):
    """Independent re-execution of primary simulation and validation (B=5000/2000)."""
    full_species = frames["legacy_primary"].loc[frames["legacy_primary"]["high_1e9"], "species"].sort_values().tolist()
    nested_species = frames["legacy_primary"].loc[frames["legacy_primary"]["high_1e10"], "species"].sort_values().tolist()
    nested_idx = np.array([full_species.index(sp) for sp in nested_species], dtype=int)
    th_specs = [(1e9, "Nc>=1e9", None), (1e10, "Nc>=1e10", nested_idx)]
    # index stored rows
    comp_idx = { (str(r["mask"]), str(r["threshold"]), round(float(r["beta"]), 12), round(float(r["sigma"]), 10),
                  str(r["mutation_scenario"]), str(r["obs_mode"])): r for _, r in comp.iterrows() }
    Bm = int(DESIGN["simulation"]["B_main"]); Bv = int(DESIGN["simulation"]["B_validation"])
    seedm = int(DESIGN["simulation"]["seed_main"]); seedv = int(DESIGN["simulation"]["seed_validation"])
    # replay primary only for baseline + fish/bird shifts? Full protocol replay baseline & all mutation? Do full.
    for si, sr in enumerate(sigmas):
        sigma = float(sr["sigma"])
        for oi, om in enumerate(("zero", "stage1_proxy")):
            fullf = {m: frames[m][frames[m]["high_1e9"]].sort_values("species").reset_index(drop=True)
                     for m in ("legacy_primary", "current_paf_matched")}
            ol = fullf["legacy_primary"]["obs_var"].to_numpy(float) if om == "stage1_proxy" else np.zeros(len(full_species))
            oc = fullf["current_paf_matched"]["obs_var"].to_numpy(float) if om == "stage1_proxy" else np.zeros(len(full_species))
            seed_scen = int(seedm + 1000 * si + 10 * oi)
            rng = np.random.default_rng(seed_scen)
            efl, efc = _paired_noise_checks(Bm, len(full_species), sigma, ol, oc, rho_mask, rng)
            for th, thn, idx in th_specs:
                use_idx = np.arange(len(full_species)) if idx is None else np.asarray(idx, int)
                subs = {m: fullf[m].iloc[use_idx].reset_index(drop=True) for m in fullf}
                eps_by = {}
                for m, ef in (("legacy_primary", efl), ("current_paf_matched", efc)):
                    z = ef[:, use_idx].copy(); z -= z.mean(axis=1, keepdims=True); eps_by[m] = z
                clade_arr = subs["legacy_primary"]["clade"].astype(str).to_numpy()
                for mut in muts:
                    for beta in BETA_GRID:
                        for m in ("legacy_primary", "current_paf_matched"):
                            X = subs[m]["X"].to_numpy(float); Xc = X - X0
                            sh = np.where(clade_arr == "Birds", mut["shift_bird"], mut["shift_fish"])
                            lm = subs[m]["log10_mu"].to_numpy(float) + sh
                            Y_adj = subs[m]["Y"].to_numpy(float) - lm
                            a_b = float(np.mean(Y_adj - beta * Xc))
                            eps = eps_by[m]
                            y_adj_sim = a_b + beta * Xc[None, :] + eps
                            Y_sim = y_adj_sim + lm[None, :]
                            theta = 4.0 * np.power(10.0, Y_sim)
                            Hsim = theta / (1.0 + (4.0 / 3.0) * theta)
                            xb = X.mean(); sxx = float(np.sum((X - xb) ** 2))
                            slope = beta + (eps @ (X - xb)) / sxx
                            rsd = np.std(eps, axis=1, ddof=1)
                            logh = np.log10(Hsim)
                            lsd = np.std(logh, axis=1, ddof=1)
                            asd = np.std(Hsim, axis=1, ddof=1)
                            lo_h = lower_h[m]; hbar = np.mean(Hsim, axis=1)
                            shift = hbar - np.mean(lo_h); up = np.max(lo_h) + shift; dn = np.min(lo_h) + shift
                            maxh = np.max(Hsim, axis=1); minh = np.min(Hsim, axis=1)
                            T = np.minimum(1.0 - maxh / up, minh / dn - 1.0)
                            obs_st = _ols(Y_adj, X, beta, X0)
                            sh_e, el_e, Tobs, rrobs, _, _ = _edge(subs[m]["H"].to_numpy(float), lo_h)
                            obs_vec = {"slope_ols": obs_st["slope"], "residual_sd_beta": obs_st["residual_sd"],
                                       "log10_H_sd": float(np.std(np.log10(subs[m]["H"]), ddof=1)),
                                       "absolute_H_sd": float(np.std(subs[m]["H"], ddof=1)),
                                       "upper_edge_T": Tobs}
                            svec = {"slope_ols": slope, "residual_sd_beta": rsd,
                                    "log10_H_sd": lsd, "absolute_H_sd": asd, "upper_edge_T": T}
                            row = comp_idx[(m, thn, round(float(beta), 12), round(float(sigma), 10), mut["name"], om)]
                            inside = []
                            for st in CORE_STATS:
                                q = _qstats_checks(svec[st], obs_vec[st], Bm)
                                assert _close(q["q025"], row[f"sim_{st}_q025"], rtol=1e-10, atol=1e-12)
                                assert _close(q["q975"], row[f"sim_{st}_q975"], rtol=1e-10, atol=1e-12)
                                assert _close(q["p_low"], row[f"sim_{st}_p_low"], rtol=1e-9, atol=1e-12)
                                assert _close(q["p_high"], row[f"sim_{st}_p_high"], rtol=1e-9, atol=1e-12)
                                assert _close(q["p_two"], row[f"sim_{st}_p_two"], rtol=1e-9, atol=1e-12)
                                assert bool(q["inside95"]) == bool(row[f"sim_{st}_inside95"])
                                assert _close(q["mcse_p_two"], row[f"sim_{st}_mcse_p_two"], rtol=1e-9, atol=1e-12)
                                if np.isfinite(q["q025_mcse"]):
                                    assert _close(q["q025_mcse"], row[f"sim_{st}_q025_mcse"], rtol=1e-8, atol=1e-12)
                                if np.isfinite(q["q975_mcse"]):
                                    assert _close(q["q975_mcse"], row[f"sim_{st}_q975_mcse"], rtol=1e-8, atol=1e-12)
                                inside.append(q["inside95"])
                            assert bool(row["joint_compatible"]) == all(inside)
    # Independent replay of validation rows, including candidate-beta residual dispersion.
    val_idx = { (str(r["mask"]), str(r["threshold"]), str(r["obs_mode"]), float(r["true_beta"]),
                 float(r["candidate_beta"]), str(r["comparison"])): r for _, r in val.iterrows() }
    cal_b = {0.0, 0.5, 1.0}; pow_b = {0.0, 0.25, 0.5, 0.75}
    for oi, om in enumerate(("zero", "stage1_proxy")):
        fullf = {m: frames[m][frames[m]["high_1e9"]].sort_values("species").reset_index(drop=True)
                 for m in ("legacy_primary", "current_paf_matched")}
        ol = fullf["legacy_primary"]["obs_var"].to_numpy(float) if om == "stage1_proxy" else np.zeros(len(full_species))
        oc = fullf["current_paf_matched"]["obs_var"].to_numpy(float) if om == "stage1_proxy" else np.zeros(len(full_species))
        for tb in sorted(cal_b | pow_b):
            sv = int(seedv + 100 * oi + int(round(tb * 1000)))
            rng = np.random.default_rng(sv)
            efl, efc = _paired_noise_checks(Bv, len(full_species), float(sigmas[[i for i,x in enumerate(sigmas) if x["is_primary"]][0]]["sigma"]), ol, oc, rho_mask, rng)
            for th, thn, idx in th_specs:
                use_idx = np.arange(len(full_species)) if idx is None else np.asarray(idx, int)
                subs = {m: fullf[m].iloc[use_idx].reset_index(drop=True) for m in fullf}
                eps_by = {}
                for m, ef in (("legacy_primary", efl), ("current_paf_matched", efc)):
                    z = ef[:, use_idx].copy(); z -= z.mean(axis=1, keepdims=True); eps_by[m] = z
                for m in ("legacy_primary", "current_paf_matched"):
                    X = subs[m]["X"].to_numpy(float); Xc = X - X0
                    lm = subs[m]["log10_mu"].to_numpy(float)
                    Y_obs = subs[m]["Y"].to_numpy(float); Y_adj_obs = Y_obs - lm
                    eps = eps_by[m]
                    a_t = float(np.mean(Y_adj_obs - tb * Xc))
                    Y_adj_sim = a_t + tb * Xc[None, :] + eps
                    Y_sim = Y_adj_sim + lm[None, :]
                    theta = 4.0 * np.power(10.0, Y_sim); Hsim = theta / (1.0 + (4.0 / 3.0) * theta)
                    xb = X.mean(); sxx = float(np.sum((X - xb) ** 2))
                    slope_sim = tb + (eps @ (X - xb)) / sxx
                    logh = np.log10(Hsim)
                    lsd = np.std(logh, axis=1, ddof=1); asd = np.std(Hsim, axis=1, ddof=1)
                    lo_h = lower_h[m]; hbar = np.mean(Hsim, axis=1)
                    shift = hbar - np.mean(lo_h); up = np.max(lo_h) + shift; dn = np.min(lo_h) + shift
                    maxh = np.max(Hsim, axis=1); minh = np.min(Hsim, axis=1)
                    T = np.minimum(1.0 - maxh / up, minh / dn - 1.0)
                    for comp_label, cb in (("calibration_at_true_beta", tb), ("reject_beta1", 1.0)):
                        if comp_label == "calibration_at_true_beta" and tb not in cal_b: continue
                        if comp_label == "reject_beta1" and tb not in pow_b: continue
                        if (m, thn, om, tb, cb, comp_label) not in val_idx: continue
                        row = val_idx[(m, thn, om, tb, cb, comp_label)]
                        a_c = np.mean(Y_adj_sim - cb * Xc[None, :], axis=1)
                        r_c = Y_adj_sim - (a_c[:, None] + cb * Xc[None, :])
                        rsim = np.std(r_c, axis=1, ddof=1)
                        _sp = float(sigmas[[i for i,x in enumerate(sigmas) if x["is_primary"]][0]]["sigma"])
                        g0 = comp[(comp["mask"] == m) & (comp["threshold"] == thn) & (comp["beta"] == cb) &
                                  (np.isclose(comp["sigma"].to_numpy(float), _sp, rtol=0, atol=1e-9)) &
                                  (comp["mutation_scenario"] == "baseline") & (comp["obs_mode"] == om)].iloc[0]
                        sim_vals = {"slope_ols": slope_sim, "residual_sd_beta": rsim,
                                    "log10_H_sd": lsd, "absolute_H_sd": asd, "upper_edge_T": T}
                        outs = []
                        for st in CORE_STATS:
                            out = (sim_vals[st] < float(g0[f"sim_{st}_q025"])) | (sim_vals[st] > float(g0[f"sim_{st}_q975"]))
                            assert _close(np.mean(out), row[f"rejection_rate_{st}"], rtol=1e-9, atol=1e-12)
                            outs.append(out)
                        jr = float(np.mean(np.any(np.column_stack(outs), axis=1)))
                        assert _close(jr, row["joint_rejection_rate"], rtol=1e-9, atol=1e-12)

def main():
    frames = {}
    g = s1.load_primary()
    gc, _, _ = s1e._corrected_current_primary(g)
    for mask, d0 in (("legacy_primary", g), ("current_paf_matched", gc)):
        d = d0.copy()
        d["H"] = pd.to_numeric(d["pi_total"], errors="coerce")
        d["nc"] = pd.to_numeric(d["nc"], errors="coerce")
        ok = (d["H"] > 0) & (d["H"] < 0.75) & (d["nc"] > 0) & d["clade"].isin(["Birds", "Fish"])
        d["theta"] = np.where(ok, d["H"] / (1.0 - 4.0 * d["H"] / 3.0), np.nan)
        d["Y"] = np.where(ok, np.log10(d["theta"] / 4.0), np.nan)
        d["X"] = np.where(ok, np.log10(d["nc"]), np.nan)
        frames[mask] = d
    cal = pd.read_csv(ROOT / "analysis/plateau_effective_sampling/stage1_neutral_calibration.tsv", sep="\t")
    mutcal = cal[cal["parameter"] == "mutation_per_generation"].set_index("clade")
    muts = pd.read_csv(ROOT / "analysis/plateau_effective_sampling/stage1_neutral_mutation_species.tsv", sep="\t")
    assert len(muts) == muts["species"].nunique() == 12
    for cl in ("Birds", "Fish"):
        v = muts.loc[muts["clade"] == cl, "mutation_rate_per_bp_generation"].astype(float).to_numpy()
        geo = float(10.0 ** np.mean(np.log10(v))); sd = float(np.std(np.log10(v), ddof=1))
        assert _close(geo, mutcal.loc[cl, "value"], rtol=1e-10)
        assert _close(sd, mutcal.loc[cl, "species_sd_log10"], rtol=1e-9)
    mu = {cl: float(mutcal.loc[cl, "value"]) for cl in ("Birds", "Fish")}
    for mask, d in frames.items():
        d["log10_mu"] = d["clade"].map({k: math.log10(v) for k, v in mu.items()})
        d["Y_adj"] = d["Y"] - d["log10_mu"]
        d["high_1e9"] = d["nc"] >= 1e9; d["high_1e10"] = d["nc"] >= 1e10
        d["lower_reference"] = (d["clade"].isin(["Birds", "Fish"]) & (d["nc"] >= 1e7) &
                                (d["nc"] < 1e9) & d["transform_valid"] if "transform_valid" in d else
                                d["clade"].isin(["Birds", "Fish"]) & (d["nc"] >= 1e7) & (d["nc"] < 1e9) & d["H"].notna())
    # X0 and cohorts
    hb = frames["legacy_primary"].loc[frames["legacy_primary"]["nc"] >= 1e9, ["species", "X"]].drop_duplicates("species").sort_values("species")
    hc = frames["current_paf_matched"].loc[frames["current_paf_matched"]["nc"] >= 1e9, ["species", "X"]].drop_duplicates("species").sort_values("species")
    assert list(hb["species"]) == list(hc["species"]) and np.allclose(hb["X"], hc["X"])
    X0 = float(np.median(hb["X"]))
    cohorts = pd.read_csv(OUT / "stage2_cohorts.tsv", sep="\t")
    assert len(cohorts) == 511
    assert int(cohorts["transform_valid"].sum()) == 292
    for mask, d in frames.items():
        sub = cohorts[cohorts["mask"] == mask]
        assert int(sub["high_1e9"].sum()) == 9 and int(sub["high_1e10"].sum()) == 5
        assert int(sub["lower_reference"].sum()) == 63
        # verify transform on all valid rows
        m = d.merge(sub[["species", "X", "Y","theta", "H", "transform_valid"]], on="species", suffixes=("", "_out"))
        ok = m["transform_valid"].astype(bool)
        assert np.allclose(m.loc[ok, "X"].to_numpy(float), m.loc[ok, "X_out"].to_numpy(float), atol=1e-12)
        assert np.allclose(m.loc[ok, "Y"].to_numpy(float), m.loc[ok, "Y_out"].to_numpy(float), atol=1e-12)
    # reference scatter and mutation scenarios
    lr = {mask: frames[mask][frames[mask]["lower_reference"]][["species", "X", "Y_adj"]].sort_values("species") for mask in frames}
    mm = lr["legacy_primary"].merge(lr["current_paf_matched"], on="species", suffixes=("_l", "_c"))
    assert len(mm) == 63
    x = 0.5 * (mm["X_l"] + mm["X_c"]); y = 0.5 * (mm["Y_adj_l"] + mm["Y_adj_c"])
    gamma, c = np.polyfit(x, y, 1); resid = y - (c + gamma * x)
    sigref = float(np.sqrt(np.sum(resid ** 2) / (len(resid) - 2)))
    rl = mm["Y_adj_l"].to_numpy(float) - (c + gamma * mm["X_l"].to_numpy(float))
    rc = mm["Y_adj_c"].to_numpy(float) - (c + gamma * mm["X_c"].to_numpy(float))
    rho = float(np.clip(np.corrcoef(rl, rc)[0, 1], 0, 1))
    refp = pd.read_csv(OUT / "stage2_reference_and_parameters.tsv", sep="\t").set_index("parameter")
    assert _close(X0, refp.loc["X0", "value"]); assert _close(sigref, refp.loc["sigma_ref", "value"])
    assert _close(float(refp.loc["rho_mask", "value"]), rho, rtol=1e-12)
    sd_b = float(muts.loc[muts["clade"] == "Birds", "mutation_rate_per_bp_generation"].astype(float).apply(np.log10).std(ddof=1))
    sd_f = float(muts.loc[muts["clade"] == "Fish", "mutation_rate_per_bp_generation"].astype(float).apply(np.log10).std(ddof=1))
    nb = int((muts["clade"] == "Birds").sum()); nf = int((muts["clade"] == "Fish").sum())
    mut_scen = {
        "baseline": (0.0, 0.0),
        "bird_plus_fish_minus_1se": (sd_b / math.sqrt(nb), -sd_f / math.sqrt(nf)),
        "bird_minus_fish_plus_1se": (-sd_b / math.sqrt(nb), sd_f / math.sqrt(nf)),
        "bird_plus_1sd": (sd_b, 0.0), "fish_plus_1sd": (0.0, sd_f),
        "bird_minus_1sd": (-sd_b, 0.0), "fish_minus_1sd": (0.0, -sd_f),
    }
    # observed stats
    obs = pd.read_csv(OUT / "stage2_observed_stats.tsv", sep="\t")
    assert len(obs) == 2 * 2 * len(BETA_GRID)
    lower_h = {mask: frames[mask].loc[frames[mask]["lower_reference"], "H"].to_numpy(float) for mask in frames}
    for _, rr in obs.iterrows():
        mask = rr["mask"]; flag = "high_1e9" if rr["threshold"] == "Nc>=1e9" else "high_1e10"
        sub = frames[mask][frames[mask][flag]].sort_values("species")
        st = _ols(sub["Y_adj"].to_numpy(float), sub["X"].to_numpy(float), float(rr["beta"]), X0)
        sh, el, T, rrg, ur, lr_ref = _edge(sub["H"].to_numpy(float), lower_h[mask])
        assert _close(rr["slope_ols"], st["slope"]); assert _close(rr["slope_se"], st["se"])
        assert _close(rr["residual_sd_beta"], st["residual_sd"])
        assert _close(rr["a_beta"], st["a_beta"])
        assert _close(rr["log10_H_sd"], np.std(np.log10(sub["H"]), ddof=1))
        assert _close(rr["absolute_H_sd"], np.std(sub["H"], ddof=1))
        assert _close(rr["upper_edge_T"], T); assert _close(rr["range_ratio"], rrg)
        assert _close(rr["mean_Y_adj"], np.mean(sub["Y_adj"]))
        assert _close(rr["median_Y_adj"], np.median(sub["Y_adj"]))
        assert _close(rr["mean_log10_H"], np.mean(np.log10(sub["H"])))
        assert _close(rr["X_mean"], np.mean(sub["X"]))
        assert _close(rr["X_min"], np.min(sub["X"])); assert _close(rr["X_max"], np.max(sub["X"]))
        assert _close(rr["mean_log10_mu_clade"], np.mean(sub["log10_mu"]))
        assert _close(rr["median_log10_mu_clade"], np.median(sub["log10_mu"]))
        assert _close(rr["residual_sd_to_sigma_ref"], st["residual_sd"] / sigref, rtol=1e-9)
        assert _close(rr["log10_H_sd_to_sigma_ref"], np.std(np.log10(sub["H"]), ddof=1) / sigref, rtol=1e-9)
        assert _close(rr["absolute_H_sd_to_sigma_ref"], np.std(sub["H"], ddof=1) / sigref, rtol=1e-9)
    # observation uncertainty table
    ot = pd.read_csv(OUT / "stage2_observation_uncertainty.tsv", sep="\t")
    win = pd.read_csv(ROOT / "analysis/plateau_effective_sampling/stage1_window_precision.tsv", sep="\t")
    wm = {(str(r["mask"]), str(r["species"])): float(r["log10_var_total"]) for _, r in win.iterrows()}
    for _m, _d in frames.items():
        _d["obs_var"] = [wm.get((_m, str(_sp)), 0.0) for _sp in _d["species"].astype(str)]
    for _, rr in ot[ot["species"] != "__group_summary__"].iterrows():
        key = (str(rr["mask"]), str(rr["species"]))
        assert _close(rr["log10_var_total"], wm.get(key, 0.0), atol=1e-15)
    for (mask, th), g in ot[ot["species"] == "__group_summary__"].groupby(["mask", "threshold"]):
        flag = "high_1e9" if th == "Nc>=1e9" else "high_1e10"
        sub = frames[mask][frames[mask][flag]].sort_values("species")
        mean_obs = float(np.mean([wm.get((mask, str(sp)), 0.0) for sp in sub["species"]]))
        for b in (0.0, 1.0):
            row = g[g["beta"] == b].iloc[0]
            st = _ols(sub["Y_adj"].to_numpy(float), sub["X"].to_numpy(float), b, X0)
            assert _close(row["raw_residual_sd"], st["residual_sd"], atol=1e-12)
            assert _close(row["mean_obs_var"], mean_obs, atol=1e-15)
            assert _close(row["observation_adjusted_residual_sd"],
                          math.sqrt(max(st["residual_sd"] ** 2 - mean_obs, 0.0)), atol=1e-12)
    # mutation sensitivity observed
    ms = pd.read_csv(OUT / "stage2_mutation_sensitivity.tsv", sep="\t")
    assert len(ms) == 2 * 2 * 7 * 2
    for _, rr in ms.iterrows():
        mask = rr["mask"]; flag = "high_1e9" if rr["threshold"] == "Nc>=1e9" else "high_1e10"
        sub = frames[mask][frames[mask][flag]].sort_values("species")
        sb, sf = mut_scen[rr["mutation_scenario"]]
        lm = sub["log10_mu"].to_numpy(float) + np.where(sub["clade"].astype(str).to_numpy() == "Birds", sb, sf)
        yadj = sub["Y"].to_numpy(float) - lm
        st = _ols(yadj, sub["X"].to_numpy(float), float(rr["beta"]), X0)
        assert _close(rr["slope_ols"], st["slope"]); assert _close(rr["residual_sd_beta"], st["residual_sd"])
    # compatibility table structure and internal consistency
    comp = pd.read_csv(OUT / "stage2_model_compatibility.tsv", sep="\t")
    sigmas = sorted(comp["sigma"].unique())
    expected_rows = 2 * 2 * len(BETA_GRID) * len(sigmas) * 7 * 2
    assert len(comp) == expected_rows
    assert set(comp["mask"]) == {"legacy_primary", "current_paf_matched"}
    assert set(comp["threshold"]) == {"Nc>=1e9", "Nc>=1e10"}
    assert set(comp["mutation_scenario"]) == set(mut_scen)
    assert set(comp["obs_mode"]) == {"zero", "stage1_proxy"}
    assert (comp["B"] == DESIGN["simulation"]["B_main"]).all()
    # nested five-species rows share the same nine-species replicate seed
    for keys, g0 in comp.groupby(["mask", "sigma", "mutation_scenario", "obs_mode", "beta"]):
        r9 = g0[g0["threshold"] == "Nc>=1e9"]
        r10 = g0[g0["threshold"] == "Nc>=1e10"]
        assert len(r9) == 1 and len(r10) == 1
        assert int(r9["seed"].iloc[0]) == int(r10["seed"].iloc[0])
        assert str(r10["nested_subset_of"].iloc[0]) == "Nc>=1e9"
    assert (comp["is_primary_sigma"] == comp["sigma"].map(lambda z: abs(float(z) - sigref) < 1e-10)).all()
    for _, rr in comp.iterrows():
        # observed core statistics finite
        for s in CORE_STATS:
            assert np.isfinite(float(rr[f"obs_{s}"]))
            assert _close(rr[f"sim_{s}_p_two"],
                          min(1.0, 2.0 * min(float(rr[f"sim_{s}_p_low"]), float(rr[f"sim_{s}_p_high"]))), atol=1e-12)
            assert float(rr[f"sim_{s}_q025"]) <= float(rr[f"sim_{s}_q50"]) <= float(rr[f"sim_{s}_q975"]) + 1e-12
            assert bool(rr[f"sim_{s}_inside95"]) == bool(float(rr[f"sim_{s}_q025"]) <= float(rr[f"obs_{s}"]) <= float(rr[f"sim_{s}_q975"]))
            _tail = min(float(rr[f"sim_{s}_p_low"]), float(rr[f"sim_{s}_p_high"]))
            _exp_mc = min(1.0, 2.0 * math.sqrt(max(_tail * (1.0 - _tail), 0.0) / (float(rr["B"]) + 1.0)))
            assert _close(rr[f"sim_{s}_mcse_p_two"], _exp_mc, atol=1e-12)
            for _q in ("q025", "q975"):
                _v = float(rr[f"sim_{s}_{_q}_mcse"])
                assert np.isnan(_v) or _v >= 0
        assert bool(rr["joint_compatible"]) == all(bool(rr[f"sim_{s}_inside95"]) for s in CORE_STATS)
        assert _close(rr["max_marginal_mcse_p_two"], max(float(rr[f"sim_{s}_mcse_p_two"]) for s in CORE_STATS), atol=1e-12)
        _margins = []
        for _s in CORE_STATS:
            _lo = float(rr[f"sim_{_s}_q025"]); _hi = float(rr[f"sim_{_s}_q975"]); _o = float(rr[f"obs_{_s}"])
            _lom = float(rr[f"sim_{_s}_q025_mcse"]); _him = float(rr[f"sim_{_s}_q975_mcse"])
            if _o < _lo:
                _m = (_o - _lo) / _lom if np.isfinite(_lom) and _lom > 0 else np.nan
            elif _o > _hi:
                _m = (_hi - _o) / _him if np.isfinite(_him) and _him > 0 else np.nan
            else:
                _m1 = (_o - _lo) / _lom if np.isfinite(_lom) and _lom > 0 else np.inf
                _m2 = (_hi - _o) / _him if np.isfinite(_him) and _him > 0 else np.inf
                _m = min(_m1, _m2)
            _margins.append(_m)
        if np.isfinite(_margins).any():
            assert _close(rr["min_interval_margin_endpoint_mcse"], np.nanmin(_margins), atol=1e-12)
            assert str(rr["min_interval_margin_stat"]) == CORE_STATS[int(np.nanargmin(_margins))]
        assert 0 <= float(rr["sim_slope_ols_p_low"]) <= 1 and 0 <= float(rr["sim_slope_ols_p_high"]) <= 1
    # observed values in compatibility table match baseline observed recomputation
    for keys, g0 in comp[comp["mutation_scenario"] == "baseline"].groupby(["mask", "threshold", "beta"]):
        mask, th, beta = keys
        flag = "high_1e9" if th == "Nc>=1e9" else "high_1e10"
        sub = frames[mask][frames[mask][flag]].sort_values("species")
        st = _ols(sub["Y_adj"].to_numpy(float), sub["X"].to_numpy(float), float(beta), X0)
        sh, el, T, rrg, _, _ = _edge(sub["H"].to_numpy(float), lower_h[mask])
        row = g0.iloc[0]
        assert _close(row["observed_slope_ols"], st["slope"]); assert _close(row["observed_residual_sd_beta"], st["residual_sd"])
        assert _close(row["observed_upper_edge_T"], T)
        assert _close(row["observed_a_beta"], st["a_beta"])
    # region and compensation output recomputation
    reg = pd.read_csv(OUT / "stage2_beta_scatter_region.tsv", sep="\t")
    regs = pd.read_csv(OUT / "stage2_beta_scatter_region_summary.tsv", sep="\t")
    assert len(reg) == len(comp.groupby(["mask", "threshold", "mutation_scenario", "obs_mode", "sigma"]))
    assert len(regs) == 2 * 2 * 7 * 2
    for _, rr in regs.iterrows():
        g0 = comp[(comp["mask"] == rr["mask"]) & (comp["threshold"] == rr["threshold"]) &
                  (comp["mutation_scenario"] == rr["mutation_scenario"]) & (comp["obs_mode"] == rr["obs_mode"])]
        assert int(rr["n_compatible_beta_sigma_pairs"]) == int(g0["joint_compatible"].sum())
        b1 = g0[(g0["beta"] == 1.0) & g0["joint_compatible"]]
        exp_min = float(b1["sigma"].min()) if len(b1) else np.nan
        if np.isfinite(exp_min):
            assert _close(rr["min_sigma_grid_compatible_beta1"], exp_min)
        else:
            assert pd.isna(rr["min_sigma_grid_compatible_beta1"])
        ok = g0[g0["joint_compatible"]]
        if len(ok):
            exp_bu = float(ok["beta"].max())
            assert _close(rr["max_beta_supported_any_sigma"], exp_bu)
            exp_comp = max(0.0, 1.0 - exp_bu)
            assert _close(rr["minimum_compensation_fraction_any_sigma"], exp_comp)
            X = frames[rr["mask"]].loc[frames[rr["mask"]][("high_1e9" if rr["threshold"] == "Nc>=1e9" else "high_1e10")], "X"].to_numpy(float)
            exp_log = exp_comp * float(X.max() - X.min())
            assert _close(rr["minimum_compensation_log10_ne_any_sigma"], exp_log)
            assert _close(rr["minimum_compensation_factor_any_sigma"], 10.0 ** exp_log, rtol=1e-8)
    # Census-interval endpoint and paired log-uniform draw recomputation.
    ci = pd.read_csv(OUT / "stage2_census_interval_sensitivity.tsv", sep="\t")
    inter = pd.read_csv(ROOT / "analysis/plateau_target/census_intervals.tsv", sep="\t")
    imap = {str(r.species).strip(): (float(r.low), float(r.high)) for _, r in inter.iterrows()}
    assert len(ci[ci["scenario"] != "loguniform_census_draws"]) == 2 * 2 * 4 * 2
    for _, rr in ci[ci["scenario"] != "loguniform_census_draws"].iterrows():
        mask = rr["mask"]; flag = "high_1e9" if rr["threshold"] == "Nc>=1e9" else "high_1e10"
        sub = frames[mask][frames[mask][flag]].sort_values("species").reset_index(drop=True)
        s2 = sub.copy()
        if rr["scenario"] != "point":
            m = s2["species"].astype(str).isin(imap).to_numpy()
            if rr["scenario"] == "low_endpoint":
                v = np.array([imap[str(sp)][0] for sp in s2.loc[m, "species"]], float)
            elif rr["scenario"] == "high_endpoint":
                v = np.array([imap[str(sp)][1] for sp in s2.loc[m, "species"]], float)
            else:
                v = np.array([math.sqrt(imap[str(sp)][0] * imap[str(sp)][1]) for sp in s2.loc[m, "species"]], float)
            s2.loc[m, "nc"] = v; s2.loc[m, "X"] = np.log10(v)
        assert int(rr["n_interval_species"]) == 2
        assert _close(rr["interval_coverage"], 2.0 / int(rr["n_high"]))
        b = float(rr["beta"])
        st = _ols(s2["Y_adj"].to_numpy(float), s2["X"].to_numpy(float), b, X0)
        sh, el, T, rrg, _, _ = _edge(s2["H"].to_numpy(float), lower_h[mask])
        assert _close(rr["slope_ols"], st["slope"]); assert _close(rr["residual_sd_beta"], st["residual_sd"])
        assert _close(rr["log10_H_sd"], np.std(np.log10(s2["H"]), ddof=1))
        assert _close(rr["absolute_H_sd"], np.std(s2["H"], ddof=1))
        assert _close(rr["upper_edge_T"], T)
    draws = ci[ci["scenario"] == "loguniform_census_draws"]
    assert len(draws) == 2 * 2 * 2
    for th in ("Nc>=1e9", "Nc>=1e10"):
        gth = draws[draws["threshold"] == th]
        assert gth["census_draw_seed"].nunique() == 1
        assert gth["census_draw_digest"].nunique() == 1
        assert gth["interval_species"].nunique() == 1
        for b in (0.0, 1.0):
            gb = gth[gth["beta"] == b]
            assert set(gb["mask"]) == {"legacy_primary", "current_paf_matched"}
            for _, rr in gb.iterrows():
                mask = rr["mask"]; flag = "high_1e9" if th == "Nc>=1e9" else "high_1e10"
                sub = frames[mask][frames[mask][flag]].sort_values("species").reset_index(drop=True)
                iv = sub[sub["species"].astype(str).isin(imap)].sort_values("species")
                assert "|".join(iv["species"].astype(str)) == str(rr["interval_species"])
                seed_c = int(rr["census_draw_seed"])
                rng = np.random.default_rng(seed_c)
                Bc = 2000
                draws01 = rng.uniform(0, 1, (Bc, len(iv)))
                lo = np.array([imap[str(sp)][0] for sp in iv["species"]], float)
                hi = np.array([imap[str(sp)][1] for sp in iv["species"]], float)
                nc_draw = 10.0 ** (np.log10(lo)[None, :] + draws01 * (np.log10(hi) - np.log10(lo))[None, :])
                assert hashlib.sha256(np.ascontiguousarray(nc_draw).tobytes()).hexdigest() == str(rr["census_draw_digest"])
                base_X = sub["X"].to_numpy(float); Y = sub["Y_adj"].to_numpy(float)
                mask_iv = sub["species"].astype(str).isin(imap).to_numpy(bool)
                slopes = []; resids = []
                for j in range(Bc):
                    xj = base_X.copy(); xj[mask_iv] = np.log10(nc_draw[j])
                    xb = xj.mean(); yb = Y.mean(); sxx = np.sum((xj - xb) ** 2)
                    slopes.append(float(np.sum((xj - xb) * (Y - yb)) / sxx))
                    ab = float(np.mean(Y - b * (xj - X0)))
                    resids.append(float(np.std(Y - (ab + b * (xj - X0)), ddof=1)))
                assert _close(rr["slope_ols"], np.median(slopes), atol=1e-12)
                assert _close(rr["slope_q025"], np.quantile(slopes, 0.025), atol=1e-12)
                assert _close(rr["slope_q975"], np.quantile(slopes, 0.975), atol=1e-12)
                assert _close(rr["residual_sd_beta"], np.median(resids), atol=1e-12)
                assert _close(rr["residual_sd_q025"], np.quantile(resids, 0.025), atol=1e-12)
                assert _close(rr["residual_sd_q975"], np.quantile(resids, 0.975), atol=1e-12)
    # Both nested thresholds must reuse the same interval-species draws.
    assert draws["census_draw_seed"].nunique() == 1
    assert draws["census_draw_digest"].nunique() == 1
    assert draws["interval_species"].nunique() == 1
    # Technical sensitivity recomputation.
    tech = pd.read_csv(OUT / "stage2_technical_sensitivity.tsv", sep="\t")
    assert (tech["analysis"] == "leave_one_high_species_out").sum() == 2 * (9 + 5) * 2
    for _, rr in tech[tech["analysis"] == "leave_one_high_species_out"].iterrows():
        flag = "high_1e9" if rr["threshold"] == "Nc>=1e9" else "high_1e10"
        sub = frames[rr["mask"]][frames[rr["mask"]][flag]].sort_values("species")
        s2 = sub[sub["species"] != rr["omitted_species"]]
        st = _ols(s2["Y_adj"].to_numpy(float), s2["X"].to_numpy(float), float(rr["beta"]), X0)
        sh, el, T, rrg, _, _ = _edge(s2["H"].to_numpy(float), lower_h[rr["mask"]])
        assert _close(rr["slope_ols"], st["slope"]); assert _close(rr["residual_sd_beta"], st["residual_sd"])
        assert _close(rr["log10_H_sd"], np.std(np.log10(s2["H"]), ddof=1))
        assert _close(rr["absolute_H_sd"], np.std(s2["H"], ddof=1))
        assert _close(rr["upper_edge_T"], T); assert _close(rr["range_ratio"], rrg)
    md = tech[tech["analysis"] == "mask_difference"]
    assert len(md) == 2 * 2
    for _, rr in md.iterrows():
        flag = "high_1e9" if rr["threshold"] == "Nc>=1e9" else "high_1e10"
        res = {}
        for mask in ("legacy_primary", "current_paf_matched"):
            sub = frames[mask][frames[mask][flag]].sort_values("species")
            st = _ols(sub["Y_adj"].to_numpy(float), sub["X"].to_numpy(float), float(rr["beta"]), X0)
            sh, el, T, rrg, _, _ = _edge(sub["H"].to_numpy(float), lower_h[mask])
            res[mask] = dict(st, log10_H_sd=float(np.std(np.log10(sub["H"]), ddof=1)),
                             absolute_H_sd=float(np.std(sub["H"], ddof=1)),
                             upper_edge_T=T, range_ratio=rrg)
        cur, leg = res["current_paf_matched"], res["legacy_primary"]
        pairs = [("slope_ols", "slope"), ("residual_sd_beta", "residual_sd"), ("a_beta", "a_beta"),
                 ("log10_H_sd", "log10_H_sd"), ("absolute_H_sd", "absolute_H_sd"),
                 ("upper_edge_T", "upper_edge_T"), ("range_ratio", "range_ratio")]
        for outk, ink in pairs:
            assert _close(rr[outk], cur[ink] - leg[ink], atol=1e-12)
    # Phylogeny sensitivity independently recomputed via R/ape from source input and tree.
    ph = pd.read_csv(OUT / "stage2_phylogeny_sensitivity.tsv", sep="\t")
    assert len(ph) == 2 and set(ph["n_high_taxa"]) == {9} and set(ph["n_contrasts"]) == {8}
    r_code = '''suppressPackageStartupMessages({library(ape)})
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
 out[[length(out)+1]] <- data.frame(mask=m, raw_slope_ols=as.numeric(coef(ols)[2]),
   pic_slope_logNc=as.numeric(coef(fit)[1]), pic_slope_se=as.numeric(sm$coefficients[1,"Std. Error"]),
   pic_resid_sd=sd(residuals(fit)), pic_r_squared=as.numeric(sm$r.squared),
   high_taxa=paste(dm$key, collapse="|"), stringsAsFactors=FALSE)
}
write.table(do.call(rbind,out), args[3], sep="\\t", row.names=FALSE, quote=FALSE)
'''
    with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False, encoding="utf-8") as tf:
        tf.write(r_code); rpath = tf.name
    outtmp = OUT / "_stage2_phylogeny_recompute.tsv"
    tree = ROOT / "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
    subprocess.check_call(["Rscript", rpath, str(OUT / "stage2_phylogeny_input.tsv"), str(tree), str(outtmp)],
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    rp = pd.read_csv(outtmp, sep="\t")
    try:
        outtmp.unlink(); Path(rpath).unlink()
    except OSError:
        pass
    for _, rr in ph.iterrows():
        rv = rp[rp["mask"] == rr["mask"]].iloc[0]
        for k in ("raw_slope_ols", "pic_slope_logNc", "pic_slope_se", "pic_resid_sd", "pic_r_squared"):
            assert _close(rr[k], rv[k], rtol=1e-8, atol=1e-10)
        assert str(rr["high_taxa"]) == str(rv["high_taxa"])
        assert set(str(rr["high_taxa"]).split("|")) == set(frames[rr["mask"]].loc[frames[rr["mask"]]["high_1e9"], "key"].astype(str))
    # upper edge
    up = pd.read_csv(OUT / "stage2_upper_edge.tsv", sep="\t")
    assert len(up) > 0
    for _, rr in up.iterrows():
        assert _close(rr["upper_edge_p_upper_tail"], rr["sim_upper_edge_T_p_high"])
        exp_sup = bool(float(rr["upper_edge_p_upper_tail"]) <= 0.05 and float(rr["observed_range_ratio"]) <= 0.95)
        assert bool(rr["upper_edge_supported"]) == exp_sup
        assert float(rr["observed_range_ratio"]) > 0
    # validation table
    val = pd.read_csv(OUT / "stage2_simulation_validation.tsv", sep="\t")
    assert len(val) == 56
    assert set(val["comparison"]) == {"calibration_at_true_beta", "reject_beta1"}
    assert (val["B_validation"] == DESIGN["simulation"]["B_validation"]).all()
    for _, rr in val.iterrows():
        assert 0 <= float(rr["joint_rejection_rate"]) <= 1
        assert _close(rr["mcse_joint_rejection"],
                      math.sqrt(float(rr["joint_rejection_rate"]) * (1 - float(rr["joint_rejection_rate"])) /
                                float(rr["B_validation"])), atol=1e-12)
        for s in CORE_STATS:
            assert 0 <= float(rr[f"rejection_rate_{s}"]) <= 1
            assert _close(rr[f"mcse_{s}"],
                          math.sqrt(float(rr[f"rejection_rate_{s}"]) * (1 - float(rr[f"rejection_rate_{s}"])) /
                                    float(rr["B_validation"])), atol=1e-12)
        if rr["comparison"] == "calibration_at_true_beta":
            assert float(rr["true_beta"]) in {0.0, 0.5, 1.0}
        else:
            assert float(rr["true_beta"]) in {0.0, 0.25, 0.5, 0.75}
    # diagnostics and validation json
    diag = pd.read_csv(OUT / "stage2_simulation_diagnostics.tsv", sep="\t")
    assert len(diag) == 2 * 2 * 7 * 2
    assert {"max_marginal_mcse_p_two", "min_interval_margin_endpoint_mcse"}.issubset(diag.columns)
    vj = json.loads((OUT / "stage2_validation.json").read_text())
    assert all(vj["passes"].values())
    # Independent replay of simulation and validation results (no reliance on stored quantiles).
    sigma_ref = float(refp.loc["sigma_ref", "value"])
    _vals = {}
    for _x in list(DESIGN["model"]["sigma_grid"]["fixed_values"]) + [sigma_ref] + [
            float(_k) * sigma_ref for _k in DESIGN["model"]["sigma_grid"]["multipliers_of_sigma_ref"]]:
        _vals.setdefault(round(float(_x), 12), float(_x))
    sigmas = [dict(sigma=float(_vals[_k]), source=("sigma_ref_pooled_lower_birds_fish" if abs(_vals[_k] - sigma_ref) < 1e-10 else "grid"),
                   is_primary=bool(abs(_vals[_k] - sigma_ref) < 1e-10)) for _k in sorted(_vals)]
    muts_list = [dict(name=k, shift_bird=v[0], shift_fish=v[1]) for k, v in mut_scen.items()]
    _replay_and_verify(frames, comp, val, X0, sigmas, muts_list, rho, lower_h)
    # optional untracked discovery note check only when present
    routing = OUT / "model_routing_evidence.json"
    if routing.exists():
        rj = json.loads(routing.read_text())
        a = rj.get("assignments", {})
        assert a.get("dialectician", {}).get("model") == "openai-codex/gpt-6.3-astra:xhigh"
        assert a.get("auditor", {}).get("model") == "openai-codex/gpt-6.3-astra:xhigh"
        assert a.get("executor_analysis", {}).get("model") == "lunaroute/deepseek-4.1-flash:max"
        assert "writing" in a and a["writing"].get("model") in ("zai/glm-5.4", "lunaroute/glm-5.3")
    clean_ev = OUT / "clean_checkout_evidence.json"
    if clean_ev.exists():
        ce = json.loads(clean_ev.read_text())
        assert ce.get("run_exit_code") == 0 and ce.get("checks_exit_code") == 0
        assert ce.get("hash_mismatches") == []
        assert ce.get("files_compared", 0) >= 17
    disc = ROOT / ".pi/dialectic/runs/d-20261226T173537-aa575a53/discoveries/stage-2.md"
    if disc.exists():
        t = disc.read_text()
        assert "## Findings" in t and "## Surprises" in t and "## Open questions" in t
    print("Stage 2 level-matched checks PASS")


if __name__ == "__main__":
    main()
