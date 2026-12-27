#!/usr/bin/env python3
"""Independent checks for Stage 3 omnibus calibration analysis."""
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
_spec = importlib.util.spec_from_file_location("stage2_run_chk", ROOT / "analysis/plateau_level_matched_stage2/run.py")
s2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s2)
D = json.loads((OUT / "stage3_design.json").read_text())
BETA = np.array(D["model"]["beta_grid"], float)
CORE = tuple(D["omnibus_statistic"]["core_statistics"])
B_CAL = int(D["omnibus_statistic"]["calibration_budgets"]["B_cal"])
B_TEST = int(D["omnibus_statistic"]["calibration_budgets"]["B_test"])
B_TOTAL = B_CAL + B_TEST
SEEDP = int(D["omnibus_statistic"]["calibration_budgets"]["seed_primary"])


def _close(a, b, rtol=1e-9, atol=1e-12):
    return abs(float(a) - float(b)) <= max(atol, rtol * abs(float(b)))


def _sigma_vals(sr):
    vals = {}
    for x in list(D["model"]["sigma_fixed"]) + [sr] + [float(k) * sr for k in D["model"]["sigma_multipliers_of_sigma_ref"]]:
        vals.setdefault(round(float(x), 12), float(x))
    return [vals[k] for k in sorted(vals)]


def _paired_noise(b, n, sigma, obs_leg, obs_cur, rho, rng):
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


def _core_stats(Y_adj, H, X, beta, lower_h):
    Y_adj = np.asarray(Y_adj, float); H = np.asarray(H, float)
    if Y_adj.ndim == 1:
        Y_adj = Y_adj[None, :]; H = H[None, :]
    X = np.asarray(X, float); xb = X.mean(); sxx = float(np.sum((X - xb) ** 2))
    yb = Y_adj.mean(axis=1, keepdims=True)
    slope = ((Y_adj - yb) @ (X - xb)) / sxx
    a_c = np.mean(Y_adj - beta * X[None, :], axis=1, keepdims=True)
    # Note: beta term uses X-X0; constant shift absorbed by a_c, residual unchanged in beta-frequency.
    resid = Y_adj - a_c - beta * X[None, :]
    rsd = np.std(resid, axis=1, ddof=1)
    lhs = np.log10(H); logsd = np.std(lhs, axis=1, ddof=1); abssd = np.std(H, axis=1, ddof=1)
    lo = np.asarray(lower_h, float); hb = np.mean(H, axis=1)
    shift = hb - lo.mean(); upper = lo.max() + shift; lower = lo.min() + shift
    mx = H.max(axis=1); mn = H.min(axis=1)
    T = np.minimum(1.0 - mx / upper, mn / lower - 1.0)
    return np.column_stack([slope, rsd, logsd, abssd, T])


def _emp_p(sorted_arr, x):
    x = np.asarray(x, float); n = len(sorted_arr)
    nl = np.searchsorted(sorted_arr, x, side="left"); nr = np.searchsorted(sorted_arr, x, side="right")
    F = np.clip((nr + 0.5 * (nr - nl)) / n, 0, 1)
    return np.minimum(1.0, 2.0 * np.minimum(F, 1.0 - F)), F


def _record(cal, test, obs):
    sc = [np.sort(cal[:, j]) for j in range(5)]
    q025 = np.array([np.quantile(a, 0.025) for a in sc])
    q975 = np.array([np.quantile(a, 0.975) for a in sc])
    med = np.array([np.median(a) for a in sc])
    ps_test = np.empty((len(test), 5))
    for j in range(5):
        ps_test[:, j], _ = _emp_p(sc[j], test[:, j])
    Mt = np.sort(np.min(ps_test, axis=1))
    ps = np.empty(5); F = np.empty(5)
    for j in range(5):
        x = float(obs[j]); n = len(sc[j])
        nl = int(np.searchsorted(sc[j], x, side="left")); nr = int(np.searchsorted(sc[j], x, side="right"))
        F[j] = min(1.0, max(0.0, (nr + 0.5 * (nr - nl)) / n)); ps[j] = min(1.0, 2.0 * min(F[j], 1 - F[j]))
    M = float(np.min(ps)); p = float((1 + np.searchsorted(Mt, M, side="right")) / (len(Mt) + 1))
    return dict(sorted_cal=sc, q025=q025, q975=q975, med=med, test_M_sorted=Mt,
                ps=ps, F=F, M=M, p_omni=p, original=bool(np.all((obs >= q025) & (obs <= q975))))


def _subset(frames, mask, idx, X0, shift):
    f = frames[mask]
    full = f[f["high_1e9"]].sort_values("species").reset_index(drop=True)
    use = full if idx is None else full.iloc[np.asarray(idx, int)].reset_index(drop=True)
    cl = use["clade"].astype(str).to_numpy()
    lm = use["log10_mu_clade"].to_numpy(float) + np.where(cl == "Birds", shift[0], shift[1])
    X = use["X"].to_numpy(float); Y = use["Y"].to_numpy(float); H = use["H"].to_numpy(float)
    return dict(species=use["species"].astype(str).tolist(), X=X, Xc=X - X0,
                Y_adj=Y - lm, H=H, logmu=lm, lower_h=frames[mask].loc[frames[mask]["lower_reference"], "H"].to_numpy(float),
                obs_var=use["obs_var"].to_numpy(float))


def _build(sub, eps, beta):
    eps = eps.copy(); eps -= eps.mean(axis=1, keepdims=True)
    Xc = sub["Xc"]; a = float(np.mean(sub["Y_adj"] - beta * Xc))
    Yadj = a + beta * Xc[None, :] + eps
    Y = Yadj + sub["logmu"][None, :]
    theta = 4.0 * np.power(10.0, Y)
    H = theta / (1.0 + (4.0 / 3.0) * theta)
    return Yadj, H


def main():
    frames, mu, muts_df, X0, imap = s2.load_inputs()
    ref = s2.reference_scatter(frames)
    sr = float(ref["sigma_ref"]); rho = float(ref["rho_mask"])
    sig_vals = _sigma_vals(sr)
    muts = s2.mutation_scenarios(mu, muts_df); baseline = muts[0]
    full_sp = frames["legacy_primary"][frames["legacy_primary"]["high_1e9"]].sort_values("species")["species"].astype(str).tolist()
    nested_sp = frames["legacy_primary"][frames["legacy_primary"]["high_1e10"]].sort_values("species")["species"].astype(str).tolist()
    nested_idx = np.array([full_sp.index(s) for s in nested_sp], int)
    grid = pd.read_csv(OUT / "stage3_omnibus_grid.tsv", sep="\t")
    assert len(grid) == 2 * 2 * len(BETA) * len(sig_vals)
    assert set(grid["mask"]) == {"legacy_primary", "current_paf_matched"}
    assert set(grid["threshold"]) == {"Nc>=1e9", "Nc>=1e10"}
    assert set(np.round(grid["beta"].unique(), 12)) == set(np.round(BETA, 12))
    assert set(np.round(grid["sigma"].unique(), 12)) == set(np.round(sig_vals, 12))
    assert (grid["B_cal"] == B_CAL).all() and (grid["B_test"] == B_TEST).all()
    # reconstruct key columns from grid for lookup
    gidx = {(str(r["mask"]), str(r["threshold"]), round(float(r["beta"]), 12), round(float(r["sigma"]), 12)): r for _, r in grid.iterrows()}
    subs = {}
    for mask in ("legacy_primary", "current_paf_matched"):
        for thn, idx in (("Nc>=1e9", None), ("Nc>=1e10", nested_idx)):
            subs[(mask, thn)] = _subset(frames, mask, idx, X0, (baseline["shift_bird"], baseline["shift_fish"]))
    # independent replay of all primary grid simulations
    rec_cache = {}
    for si, sigma in enumerate(sig_vals):
        seed = int(SEEDP + 1000 * si)
        rng = np.random.default_rng(seed)
        el, ec = _paired_noise(B_TOTAL, 9, sigma, np.zeros(9), np.zeros(9), rho, rng)
        for beta in BETA:
            for mask in ("legacy_primary", "current_paf_matched"):
                efull = ec if mask == "current_paf_matched" else el
                for thn, idx in (("Nc>=1e9", None), ("Nc>=1e10", nested_idx)):
                    sub = subs[(mask, thn)]
                    eps = (efull if idx is None else efull[:, idx]).copy()
                    Yadj, H = _build(sub, eps, float(beta))
                    stats = _core_stats(Yadj, H, sub["X"], float(beta), sub["lower_h"])
                    obs = _core_stats(sub["Y_adj"], sub["H"], sub["X"], float(beta), sub["lower_h"])[0]
                    rec = _record(stats[:B_CAL], stats[B_CAL:], obs)
                    rec_cache[(mask, thn, round(float(beta), 12), round(float(sigma), 12))] = rec
                    row = gidx[(mask, thn, round(float(beta), 12), round(float(sigma), 12))]
                    assert int(row["seed_calibration"]) == seed
                    assert _close(row["p_omni"], rec["p_omni"]); assert _close(row["M_obs"], rec["M"])
                    assert _close(row["p_omni_mcse"], math.sqrt(rec["p_omni"] * (1 - rec["p_omni"]) / (B_TEST + 1)))
                    assert bool(row["original_compatible"]) == rec["original"]
                    assert bool(row["calibrated_compatible"]) == bool(rec["p_omni"] > 0.05)
                    for j, s in enumerate(CORE):
                        assert _close(row[f"obs_{s}"], obs[j])
                        assert _close(row[f"cal_median_{s}"], rec["med"][j])
                        assert _close(row[f"cal_q025_{s}"], rec["q025"][j])
                        assert _close(row[f"cal_q975_{s}"], rec["q975"][j])
                        assert _close(row[f"p_low_{s}"], rec["F"][j])
                        assert _close(row[f"p_high_{s}"], 1.0 - rec["F"][j])
                        assert _close(row[f"p_two_{s}"], rec["ps"][j])
                        assert str(row[f"direction_{s}"]) == ("above" if obs[j] > rec["med"][j] else "below")
    # fixed/free tables consistency
    fixed = pd.read_csv(OUT / "stage3_fixed_reference.tsv", sep="\t")
    assert len(fixed) == 4
    for _, r in fixed.iterrows():
        sub = grid[(grid["mask"] == r["mask"]) & (grid["threshold"] == r["threshold"]) &
                   np.isclose(grid["sigma"], sr, atol=1e-9)]
        comp = sub[sub["calibrated_compatible"]]
        assert int(r["n_beta"]) == len(BETA) and int(r["n_compatible"]) == len(comp)
        assert r["beta0_compatible"] == bool(sub.loc[np.isclose(sub["beta"], 0), "calibrated_compatible"].iloc[0])
        assert r["beta1_compatible"] == bool(sub.loc[np.isclose(sub["beta"], 1), "calibrated_compatible"].iloc[0])
    fr = pd.read_csv(OUT / "stage3_free_scatter.tsv", sep="\t")
    fs = pd.read_csv(OUT / "stage3_free_scatter_summary.tsv", sep="\t")
    assert len(fr) == int(grid["calibrated_compatible"].sum())
    for _, r in fs.iterrows():
        g = grid[(grid["mask"] == r["mask"]) & (grid["threshold"] == r["threshold"])]
        assert int(r["n_compatible_pairs"]) == int(g["calibrated_compatible"].sum())
        assert r["beta1_any_sigma_compatible"] == bool(((g["beta"] == 1.0) & g["calibrated_compatible"]).any())
    # dependence-aware summary
    dep = pd.read_csv(OUT / "stage3_dependence_aware_summary.tsv", sep="\t")
    assert len(dep) == len(BETA) * len(sig_vals)
    for _, r in dep.iterrows():
        vals = [float(r[c]) for c in ("p_legacy_full", "p_legacy_nested", "p_current_full", "p_current_nested")]
        assert int(r["n_reject"]) == sum(v <= .05 for v in vals)
        assert int(r["n_compatible"]) == sum(v > .05 for v in vals)
        exp = "all_four_reject" if r["n_reject"] == 4 else ("all_four_compatible" if r["n_compatible"] == 4 else "mixed")
        assert str(r["dependence_class"]) == exp
    # contributions consistency
    contrib = pd.read_csv(OUT / "stage3_stat_contributions.tsv", sep="\t")
    for _, r in contrib.iterrows():
        row = gidx[(r["mask"], r["threshold"], round(float(r["beta"]), 12), round(float(r["sigma"]), 12))]
        assert _close(r["p_two"], row[f"p_two_{r['statistic']}"])
        assert _close(r["p_omni"], row["p_omni"])
        assert str(r["statistic"]) == str(row["driving_stat"]) if bool(r["is_min_p"]) else True
    # validation table: independently replay all 180 rows
    val = pd.read_csv(OUT / "stage3_calibration_validation.tsv", sep="\t")
    assert len(val) == 180
    # reconstruct true settings ordering exactly as run.py
    size_bs = D["validation"]["size_settings"]["beta"]; size_ms = D["validation"]["size_settings"]["sigma_multipliers"]
    settings = {}
    for b in size_bs:
        for m in size_ms: settings.setdefault((float(b), float(m)), set()).add("size")
    p1 = D["validation"]["power_settings"]["reject_beta1"]
    for b in p1["true_beta"]: settings.setdefault((float(b), float(p1["true_sigma_multiplier"])), set()).add("reject_beta1")
    p0 = D["validation"]["power_settings"]["distinguish_beta0_from_small_positive"]
    for b in p0["true_beta"]: settings.setdefault((float(b), float(p0["true_sigma_multiplier"])), set()).add("distinguish_beta0_from_small_positive")
    ps = D["validation"]["power_settings"]["reject_reference_scatter"]
    for m in ps["true_sigma_multipliers"]: settings.setdefault((float(ps["true_beta"][0]), float(m)), set()).add("reject_reference_scatter")
    val_idx = {(str(r["mask"]), str(r["threshold"]), str(r["purpose"]), round(float(r["true_beta"]), 12),
                round(float(r["candidate_beta"]), 12), round(float(r["true_sigma"]), 12), round(float(r["candidate_sigma"]), 12)): r
               for _, r in val.iterrows()}
    BVAL = int(D["validation"]["B_val"]); SEEDV = int(D["validation"]["seed_validation"])
    for idx_setting, ((tb, mult), purposes) in enumerate(sorted(settings.items())):
        true_sigma = float(sr * mult); seed = int(SEEDV + 1000 * idx_setting)
        rng = np.random.default_rng(seed)
        el, ec = _paired_noise(BVAL, 9, true_sigma, np.zeros(9), np.zeros(9), rho, rng)
        test_specs = []
        if "size" in purposes: test_specs.append(("size", tb, true_sigma))
        if "reject_beta1" in purposes: test_specs.append(("reject_beta1", float(p1["candidate_beta"]), float(p1["candidate_sigma_multiplier"] * sr)))
        if "distinguish_beta0_from_small_positive" in purposes: test_specs.append(("distinguish_beta0", float(p0["candidate_beta"]), float(p0["candidate_sigma_multiplier"] * sr)))
        if "reject_reference_scatter" in purposes: test_specs.append(("reject_reference_scatter", float(ps["candidate_beta"]), float(ps["candidate_sigma_multiplier"] * sr)))
        for mask in ("legacy_primary", "current_paf_matched"):
            efull = ec if mask == "current_paf_matched" else el
            for thn, idx in (("Nc>=1e9", None), ("Nc>=1e10", nested_idx)):
                sub = subs[(mask, thn)]
                Yadj, H = _build(sub, efull if idx is None else efull[:, idx], tb)
                for purpose, cb, cs in test_specs:
                    sg = min(sig_vals, key=lambda z: abs(z - cs))
                    assert abs(sg - cs) < 1e-8
                    # locate calibration from cache
                    rec = rec_cache[(mask, thn, round(float(cb), 12), round(float(sg), 12))]
                    stats = _core_stats(Yadj, H, sub["X"], float(cb), sub["lower_h"])
                    ps_mat = np.empty((BVAL, 5)); orig = np.ones(BVAL, dtype=bool)
                    for j in range(5):
                        ps_mat[:, j], _ = _emp_p(rec["sorted_cal"][j], stats[:, j])
                        orig &= (stats[:, j] >= rec["q025"][j]) & (stats[:, j] <= rec["q975"][j])
                    M = ps_mat.min(axis=1)
                    pv = (1 + np.searchsorted(rec["test_M_sorted"], M, side="right")) / (len(rec["test_M_sorted"]) + 1)
                    rc = float(np.mean(pv <= .05)); ro = float(np.mean(~orig))
                    rr = val_idx[(mask, thn, purpose, round(float(tb), 12), round(float(cb), 12), round(true_sigma, 12), round(float(sg), 12))]
                    assert _close(rr["rejection_rate_calibrated"], rc, atol=1e-12)
                    assert _close(rr["rejection_rate_original"], ro, atol=1e-12)
                    assert _close(rr["mcse_calibrated"], math.sqrt(rc * (1 - rc) / BVAL), atol=1e-12)
    sz = val[val["purpose"] == "size"]
    assert all(abs(float(x) - .05) <= float(D["validation"]["size_tolerance_abs"]) for x in sz["rejection_rate_calibrated"])
    # contrast analysis exact replay
    con = pd.read_csv(OUT / "stage3_cohort_contrast.tsv", sep="\t")
    assert len(con) == 10
    BC = int(__import__("re").search(r"B_contrast=(\d+)", str(D["direct_cohort_contrast"]["null_reference"])).group(1))
    SC = int(__import__("re").search(r"seed_contrast=(\d+)", str(D["direct_cohort_contrast"]["null_reference"])).group(1))
    for mi, mult in enumerate([0.5, 0.75, 1.0, 1.25, 1.5]):
        sigma = float(sr * mult); seed = int(SC + 1000 * mi)
        rng = np.random.default_rng(seed); el, ec = _paired_noise(BC, 9, sigma, np.zeros(9), np.zeros(9), rho, rng)
        for mask in ("legacy_primary", "current_paf_matched"):
            efull = ec if mask == "current_paf_matched" else el
            subf = subs[(mask, "Nc>=1e9")]; subn = subs[(mask, "Nc>=1e10")]
            c_obs = float(_core_stats(subf["Y_adj"], subf["H"], subf["X"], 0.0, subf["lower_h"])[0, 0] -
                          _core_stats(subn["Y_adj"], subn["H"], subn["X"], 0.0, subn["lower_h"])[0, 0])
            xf = subf["X"]; xb = xf.mean(); xn = subn["X"]; xbn = xn.mean()
            c_sim = (efull @ (xf - xb)) / np.sum((xf - xb) ** 2) - (efull[:, nested_idx] @ (xn - xbn)) / np.sum((xn - xbn) ** 2)
            row = con[(con["mask"] == mask) & np.isclose(con["sigma_multiplier"], mult)].iloc[0]
            assert _close(row["observed_contrast"], c_obs)
            assert _close(row["null_mean"], np.mean(c_sim)); assert _close(row["null_sd"], np.std(c_sim, ddof=1))
            lo = (1 + np.sum(c_sim <= c_obs)) / (BC + 1); hi = (1 + np.sum(c_sim >= c_obs)) / (BC + 1)
            p2 = min(1.0, 2 * min(lo, hi))
            assert _close(row["p_low"], lo); assert _close(row["p_high"], hi); assert _close(row["p_two"], p2)
    # LOO exact replay for all 56 rows
    loo = pd.read_csv(OUT / "stage3_influence_loo.tsv", sep="\t")
    assert len(loo) == 56
    BLc = int(D["leave_one_out"]["budgets"]["B_loo_cal"]); BLt = int(D["leave_one_out"]["budgets"]["B_loo_test"])
    SL = int(D["leave_one_out"]["budgets"]["seed_loo"])
    deletion_sets = [("Nc>=1e9", sp, [i for i in range(9) if i != k]) for k, sp in enumerate(full_sp)]
    deletion_sets += [("Nc>=1e10", full_sp[pos], [i for i in nested_idx if i != pos]) for pos in nested_idx]
    for di, (thn, omitted, keep) in enumerate(deletion_sets):
        seed = int(SL + 1000 * di); rng = np.random.default_rng(seed)
        el, ec = _paired_noise(BLc + BLt, 9, sr, np.zeros(9), np.zeros(9), rho, rng)
        for mask in ("legacy_primary", "current_paf_matched"):
            efull = ec if mask == "current_paf_matched" else el
            f = frames[mask]; full = f[f["high_1e9"]].sort_values("species").reset_index(drop=True)
            use = full.iloc[np.asarray(keep, int)].reset_index(drop=True)
            cl = use["clade"].astype(str).to_numpy(); lm = use["log10_mu_clade"].to_numpy(float) + np.where(cl == "Birds", baseline["shift_bird"], baseline["shift_fish"])
            X = use["X"].to_numpy(float); Xc = X - X0; Yadj_obs = use["Y"].to_numpy(float) - lm
            H_obs = use["H"].to_numpy(float); lower_h = frames[mask].loc[frames[mask]["lower_reference"], "H"].to_numpy(float)
            for cb in D["leave_one_out"]["candidate_models"]:
                beta = float(cb[0]); sg = min(sig_vals, key=lambda z: abs(z - sr * float(cb[1])))
                eps = efull[:, np.asarray(keep, int)].copy(); eps -= eps.mean(axis=1, keepdims=True)
                a = float(np.mean(Yadj_obs - beta * Xc))
                Yadj = a + beta * Xc[None, :] + eps; Y = Yadj + lm[None, :]
                theta = 4.0 * np.power(10.0, Y); H = theta / (1.0 + (4.0 / 3.0) * theta)
                stats = _core_stats(Yadj, H, X, beta, lower_h)
                obs = _core_stats(Yadj_obs, H_obs, X, beta, lower_h)[0]
                rec = _record(stats[:BLc], stats[BLc:], obs)
                row = loo[(loo["mask"] == mask) & (loo["threshold"] == thn) &
                          (loo["omitted_species"] == omitted) & np.isclose(loo["candidate_beta"], beta)].iloc[0]
                assert _close(row["p_omni"], rec["p_omni"]); assert _close(row["p_omni_baseline"],
                    rec_cache[(mask, thn, round(beta, 12), round(sg, 12))]["p_omni"])
                assert bool(row["original_compatible"]) == rec["original"]
    # phylogeny independently recomputed with R/ape
    ph = pd.read_csv(OUT / "stage3_phylogeny_sensitivity.tsv", sep="\t")
    assert len(ph) == 2
    rcode = '''suppressPackageStartupMessages({library(ape)})
args <- commandArgs(trailingOnly=TRUE); d <- read.delim(args[1], sep="\\t"); tree <- read.tree(args[2]); out <- list()
for (m in unique(d$mask)) {
 dm <- d[d$mask==m,,drop=FALSE]; htr <- keep.tip(tree, dm$key); dm <- dm[match(htr$tip.label,dm$key),,drop=FALSE]
 x<-dm$X; names(x)<-dm$key; y<-dm$Y_adj; names(y)<-dm$key; px<-pic(x,htr); py<-pic(y,htr)
 fit<-lm(py~px-1); sm<-summary(fit); ols<-lm(dm$Y_adj~dm$X)
 out[[length(out)+1]]<-data.frame(mask=m, raw_slope_ols=as.numeric(coef(ols)[2]), pic_slope_logNc=as.numeric(coef(fit)[1]),
 pic_slope_se=as.numeric(sm$coefficients[1,"Std. Error"]), pic_resid_sd=sd(residuals(fit)), pic_r_squared=as.numeric(sm$r.squared), high_taxa=paste(dm$key,collapse="|"))
}
write.table(do.call(rbind,out), args[3], sep="\\t", row.names=FALSE, quote=FALSE)'''
    with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False) as tf:
        tf.write(rcode); rp = tf.name
    outp = OUT / "_stage3_phylo_check.tsv"; tree = ROOT / "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
    subprocess.check_call(["Rscript", rp, str(OUT / "stage3_phylogeny_input.tsv"), str(tree), str(outp)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    rp_df = pd.read_csv(outp, sep="\t")
    try: outp.unlink(); Path(rp).unlink()
    except OSError: pass
    for _, r in ph.iterrows():
        rv = rp_df[rp_df["mask"] == r["mask"]].iloc[0]
        for k in ("raw_slope_ols", "pic_slope_logNc", "pic_slope_se", "pic_resid_sd", "pic_r_squared"):
            assert _close(r[k], rv[k], rtol=1e-8, atol=1e-10)
        assert str(r["high_taxa"]) == str(rv["high_taxa"])
    # composite/internal summary checks
    comp = pd.read_csv(OUT / "stage3_composite_adequacy.tsv", sep="\t")
    assert len(comp) == 4 and comp["p_composite"].between(0, 1).all()
    pat = pd.read_csv(OUT / "stage3_cohort_discrepancy.tsv", sep="\t")
    assert len(pat) == 15 and pat["freq_original_pattern"].between(0, 1).all()
    sens = pd.read_csv(OUT / "stage3_sensitivity_omnibus.tsv", sep="\t")
    assert len(sens) == 1344 and sens["p_omni"].between(0, 1).all()
    vj = json.loads((OUT / "stage3_validation.json").read_text())
    assert all(vj["passes"].values())
    # optional evidence files only if present (no .pi dependency)
    routing = OUT / "model_routing_evidence.json"
    if routing.exists():
        rj = json.loads(routing.read_text()); a = rj.get("assignments", {})
        assert a.get("dialectician", {}).get("model") == "openai-codex/gpt-6.3-astra:xhigh"
        assert a.get("auditor", {}).get("model") == "openai-codex/gpt-6.3-astra:xhigh"
        assert a.get("executor_analysis", {}).get("model") == "lunaroute/deepseek-4.1-flash:max"
        assert a.get("writing", {}).get("model") in ("zai/glm-5.4", "lunaroute/glm-5.3")
    clean_ev = OUT / "clean_checkout_evidence.json"
    if clean_ev.exists():
        ce = json.loads(clean_ev.read_text())
        assert ce.get("run_exit_code") == 0 and ce.get("checks_exit_code") == 0
        assert ce.get("hash_mismatches") == []
    note = ROOT / ".pi/dialectic/runs/d-20261226T173537-aa575a53/discoveries/stage-3.md"
    if note.exists():
        t = note.read_text()
        assert "## Findings" in t and "## Surprises" in t and "## Open questions" in t
    print("Stage 3 omnibus calibration checks PASS")


if __name__ == "__main__":
    main()
