#!/usr/bin/env python3
"""Independent checks for Stage 4 mask-influence and deletion-stability outputs."""
from __future__ import annotations
import hashlib
import importlib.util
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
D = json.loads((OUT / "stage4_design.json").read_text())
sys.path.insert(0, str(ROOT / "analysis"))
_spec = importlib.util.spec_from_file_location("stage2_run", ROOT / "analysis/plateau_level_matched_stage2/run.py")
s2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s2)
MASKS = tuple(D["species_and_input_alignment"]["masks"])
FULL_SPECIES = tuple(D["species_and_input_alignment"]["full_species_sorted"])
NESTED_SPECIES = tuple(D["species_and_input_alignment"]["nested_species_sorted"])
BETA = tuple(float(x) for x in D["model_and_statistics"]["beta_grid"])
SIGMA4 = tuple(float(x) for x in D["model_and_statistics"]["sigma_grid"]["stage4_sigma_grid_sorted"])
SIGMA_POOL = float(D["species_and_input_alignment"]["frozen_reference_parameters"]["sigma_ref_pooled"])
SIGMA_LEG = float(D["species_and_input_alignment"]["frozen_reference_parameters"]["sigma_ref_legacy_only"])
SIGMA_CUR = float(D["species_and_input_alignment"]["frozen_reference_parameters"]["sigma_ref_current_only"])
COMMON_ABS = tuple(float(x) for x in D["model_and_statistics"]["sigma_grid"]["common_absolute_sigma_values"])
KEY_BETAS = (0.0, 0.01, 0.025, 0.05, 0.075, 0.1, 1.0)
SP_BETAS = (0.01, 0.025, 0.05, 0.075, 0.1)
CORE = tuple(D["model_and_statistics"]["core_statistics"])
B_CAL = int(D["deletion_rescans"]["simulation_budget"]["B_cal"])
B_TEST = int(D["deletion_rescans"]["simulation_budget"]["B_test"])
B_TOT = B_CAL + B_TEST
B_CONF = int(D["boundary_confirmation"]["simulation_budget"]["B_cal"])
B_CONF_TEST = int(D["boundary_confirmation"]["simulation_budget"]["B_test"])
B_VAL = int(D["validation"]["B_val"])


def cseed(salt, key, beta, sigma):
    s = f"{salt}|{key}|{float(beta):.12g}|{float(sigma):.12g}"
    return int.from_bytes(hashlib.sha256(s.encode()).digest()[:8], "big") % 2147483647


def _nearest(vals, target):
    vals = list(vals); i = int(np.argmin(np.abs(np.asarray(vals, float) - float(target))))
    if abs(vals[i] - target) > 1e-8 * max(1.0, abs(target)):
        raise KeyError(target)
    return float(vals[i])


def _sigkey(x):
    return round(float(x), 12)


def load_indep():
    frames, mu_by_clade, muts_df, X0, inter_map = s2.load_inputs()
    ref = s2.reference_scatter(frames)
    rho = float(ref["rho_mask"]); sr = float(ref["sigma_ref"])
    assert abs(float(X0) - float(D["species_and_input_alignment"]["X0"])) <= 1e-12
    assert abs(rho - float(D["species_and_input_alignment"]["frozen_reference_parameters"]["rho_mask"])) <= 1e-12
    assert abs(sr - SIGMA_POOL) <= 1e-12
    assert abs(float(ref["sigma_ref_legacy"]) - SIGMA_LEG) <= 1e-12
    assert abs(float(ref["sigma_ref_current"]) - SIGMA_CUR) <= 1e-12
    full = frames["legacy_primary"][frames["legacy_primary"]["high_1e9"]].sort_values("species")["species"].astype(str).tolist()
    nested = frames["legacy_primary"][frames["legacy_primary"]["high_1e10"]].sort_values("species")["species"].astype(str).tolist()
    assert full == list(FULL_SPECIES) and nested == list(NESTED_SPECIES)
    for m in MASKS:
        assert frames[m][frames[m]["high_1e9"]].sort_values("species")["species"].astype(str).tolist() == full
        assert frames[m][frames[m]["high_1e10"]].sort_values("species")["species"].astype(str).tolist() == nested
    fl = frames["legacy_primary"][frames["legacy_primary"]["high_1e9"]].sort_values("species").reset_index(drop=True)
    fc = frames["current_paf_matched"][frames["current_paf_matched"]["high_1e9"]].sort_values("species").reset_index(drop=True)
    for col in ("nc", "X", "X_minus_X0", "log10_mu_clade"):
        assert np.allclose(fl[col].to_numpy(float), fc[col].to_numpy(float), atol=1e-12, rtol=0)
    assert fl["clade"].astype(str).tolist() == fc["clade"].astype(str).tolist()
    lower = frames["legacy_primary"].loc[frames["legacy_primary"]["lower_reference"], "species"].astype(str).sort_values().tolist()
    assert lower == frames["current_paf_matched"].loc[frames["current_paf_matched"]["lower_reference"], "species"].astype(str).sort_values().tolist() and len(lower) == 63
    return dict(frames=frames, rho=rho, sigma_ref=sr, X0=float(X0), full=full, nested=nested,
                nested_idx=np.array([full.index(x) for x in nested], int),
                lower=lower, lower_h={m: frames[m].loc[frames[m]["lower_reference"], "H"].to_numpy(float) for m in MASKS},
                obs_full={m: frames[m][frames[m]["high_1e9"]].sort_values("species")["obs_var"].to_numpy(float) for m in MASKS})


def mk_subset(data, mask, th, retained=None, state=None, obs_source=None):
    if state is not None:
        hs = state[0]; ls = state[1]
        hsrc = "legacy_primary" if hs == "L" else "current_paf_matched"
        lsrc = "legacy_primary" if ls == "L" else "current_paf_matched"
        sp = list(FULL_SPECIES if th == "Nc>=1e9" else NESTED_SPECIES)
        fb = data["frames"]["legacy_primary"][data["frames"]["legacy_primary"]["high_1e9"]].sort_values("species").reset_index(drop=True)
        hf = data["frames"][hsrc][data["frames"][hsrc]["high_1e9"]].sort_values("species").reset_index(drop=True)
        b = fb.assign(_sp=fb["species"].astype(str)).set_index("_sp").loc[sp].reset_index(drop=True)
        hh = hf.assign(_sp=hf["species"].astype(str)).set_index("_sp").loc[sp].reset_index(drop=True)
        assert b["species"].astype(str).tolist() == hh["species"].astype(str).tolist() == sp
        assert b["clade"].astype(str).tolist() == hh["clade"].astype(str).tolist()
        for col in ("nc", "X", "log10_mu_clade"):
            assert np.allclose(b[col].to_numpy(float), hh[col].to_numpy(float), atol=1e-12, rtol=0)
        H = hh["H"].to_numpy(float); ok = (H > 0) & (H < 0.75); assert ok.all()
        theta = H / (1.0 - 4.0 * H / 3.0); Y = np.log10(theta / 4.0)
        lm = b["log10_mu_clade"].to_numpy(float)
        X = b["X"].to_numpy(float)
        ov = b["obs_var"].to_numpy(float)
        if obs_source is not None:
            osrc = "legacy_primary" if obs_source == "L" else "current_paf_matched"
            of = data["frames"][osrc][data["frames"][osrc]["high_1e9"]].sort_values("species").reset_index(drop=True)
            of = of.assign(_sp=of["species"].astype(str)).set_index("_sp").loc[sp].reset_index(drop=True)
            ov = of["obs_var"].to_numpy(float)
        return dict(species=sp, X=X, Xc=X - data["X0"], Y_adj_obs=Y - lm, H_obs=H, logmu=lm,
                    obs_var=ov, lower_h=data["lower_h"][lsrc], th=th, state=state, mask="state")
    fr = data["frames"][mask]
    full = fr[fr["high_1e9"]].sort_values("species").reset_index(drop=True)
    if retained is None:
        use = full if th == "Nc>=1e9" else full.assign(_sp=full["species"].astype(str)).set_index("_sp").loc[list(NESTED_SPECIES)].reset_index(drop=True)
    else:
        use = full.assign(_sp=full["species"].astype(str)).set_index("_sp").loc[list(retained)].reset_index(drop=True)
    cl = use["clade"].astype(str).to_numpy(); lm = use["log10_mu_clade"].to_numpy(float)
    X = use["X"].to_numpy(float); H = use["H"].to_numpy(float); Y = use["Y"].to_numpy(float)
    return dict(species=use["species"].astype(str).tolist(), X=X, Xc=X - data["X0"], Y_adj_obs=Y - lm,
                H_obs=H, logmu=lm, obs_var=use["obs_var"].to_numpy(float), lower_h=data["lower_h"][mask],
                th=th, state=None, mask=mask)


def c_stats(Y_adj, H, X, beta, lower_h):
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
    Hbar = np.mean(H, axis=1); shift = Hbar - np.mean(lo)
    upper_ref = np.max(lo) + shift; lower_ref = np.min(lo) + shift
    short = 1.0 - np.max(H, axis=1) / upper_ref
    elev = np.min(H, axis=1) / lower_ref - 1.0
    return np.column_stack([slope, rsd, logsd, abssd, np.minimum(short, elev)])


def c_emp2(sorted_arr, values):
    values = np.asarray(values, float); n = len(sorted_arr)
    nl = np.searchsorted(sorted_arr, values, side="left"); nr = np.searchsorted(sorted_arr, values, side="right")
    F = np.clip((nr + 0.5 * (nr - nl)) / n, 0.0, 1.0)
    return np.minimum(1.0, 2.0 * np.minimum(F, 1.0 - F)), F


def c_rec(cal, test, obs):
    sc = [np.sort(cal[:, j]) for j in range(5)]
    q25 = np.array([np.quantile(a, .025) for a in sc]); q975 = np.array([np.quantile(a, .975) for a in sc])
    med = np.array([np.median(a) for a in sc])
    pst = np.empty((test.shape[0], 5))
    for j in range(5): pst[:, j], _ = c_emp2(sc[j], test[:, j])
    ts = np.sort(np.min(pst, axis=1))
    ps = np.empty(5); Fo = np.empty(5)
    for j in range(5):
        x = float(obs[j]); nl = int(np.searchsorted(sc[j], x, "left")); nr = int(np.searchsorted(sc[j], x, "right"))
        F = min(1.0, max(0.0, (nr + .5 * (nr - nl)) / len(sc[j]))); Fo[j] = F
        ps[j] = min(1.0, 2.0 * min(F, 1.0 - F))
    p = float((1.0 + np.searchsorted(ts, float(np.min(ps)), side="right")) / (len(ts) + 1.0))
    return dict(sorted_cal=sc, q025=q25, q975=q975, med=med, test_M_sorted=ts, ps_obs=ps, F_obs=Fo,
                p_omni=p, original_compatible=bool(np.all((obs >= q25) & (obs <= q975))))


def c_sim(sub, eps, beta):
    e = np.asarray(eps, float).copy(); e -= e.mean(axis=1, keepdims=True)
    Xc = sub["Xc"]; a = float(np.mean(sub["Y_adj_obs"] - float(beta) * Xc))
    Ya = a + float(beta) * Xc[None, :] + e
    Y = Ya + sub["logmu"][None, :]; th = 4.0 * np.power(10.0, Y)
    H = th / (1.0 + (4.0 / 3.0) * th)
    return Ya, H


def c_obs(sub, beta):
    return c_stats(sub["Y_adj_obs"], sub["H_obs"], sub["X"], float(beta), sub["lower_h"])[0]


def c_record(sub, eps, beta, bc, bt):
    Ya, H = c_sim(sub, eps, beta)
    st = c_stats(Ya, H, sub["X"], float(beta), sub["lower_h"])
    obs = c_obs(sub, beta)
    return c_rec(st[:bc], st[bc:bc + bt], obs), obs


def des_defs():
    return list(D["deletion_rescans"]["designs"])


def datasets():
    reg = {}
    for d in des_defs():
        reg[d["design_id"]] = ("deletion", d)
    for st in ("LL", "CL", "LC", "CC"):
        for th in ("Nc>=1e9", "Nc>=1e10"):
            reg[f"substitution|{st}|{th}"] = ("substitution", (st, th))
    for m in MASKS:
        for th in ("Nc>=1e9", "Nc>=1e10"):
            reg[f"baseline_matched|{m}|{th}"] = ("baseline_matched", (m, th))
    return reg


def val_settings():
    slo = _nearest(SIGMA4, .5 * SIGMA_POOL); shi = _nearest(SIGMA4, 1.5 * SIGMA_POOL)
    return [(b, SIGMA_POOL) for b in (0.0, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0)] + [(0.0, slo), (0.0, shi)]


def make_subset_for_key(data, key):
    if key.startswith("baseline_matched|"):
        _, m, th = key.split("|"); return mk_subset(data, m, th)
    if key.startswith("substitution|"):
        _, st, th = key.split("|"); return mk_subset(data, None, th, state=st)
    d = [x for x in des_defs() if x["design_id"] == key][0]
    return mk_subset(data, d["mask"], d["threshold"], retained=d["retained_species"])


_G = {}


def init_check_worker():
    data = load_indep()
    reg = datasets()
    _G["data"] = data; _G["reg"] = reg
    _G["val_need"] = {}
    for key in reg:
        for b, s in val_settings():
            _G["val_need"].setdefault((_sigkey(s), round(float(b), 12)), set()).add(key)
    _G["subs"] = {(m, th): mk_subset(data, m, th) for m in MASKS for th in ("Nc>=1e9", "Nc>=1e10")}
    _G["dsubs"] = {d["design_id"]: mk_subset(data, d["mask"], d["threshold"], retained=d["retained_species"]) for d in des_defs()}
    _G["ssubs"] = {(st, th, ov): mk_subset(data, None, th, state=st, obs_source=ov)
                   for st in ("LL", "CL", "LC", "CC") for th in ("Nc>=1e9", "Nc>=1e10") for ov in (None, "L", "C")}


def check_sigma(args):
    si, sigma = args
    data = _G["data"]; reg = _G["reg"]; subs = _G["subs"]; dsubs = _G["dsubs"]; ssubs = _G["ssubs"]
    sigma = float(sigma); out = dict(br=[], base=[], dele=[], sub=[], obs=[], recs={})
    # Stage 3 baseline exact reproduction
    s3_sigmas = sorted([x for x in SIGMA4 if abs(x - SIGMA_LEG) > 1e-12 and abs(x - SIGMA_CUR) > 1e-12])
    if any(abs(sigma - x) <= 1e-12 for x in s3_sigmas):
        si3 = [i for i, x in enumerate(s3_sigmas) if abs(sigma - x) <= 1e-12][0]
        seed3 = 20270103 + 1000 * si3; rng = np.random.default_rng(seed3)
        el, ec = s2._paired_noise(8000, 9, sigma, np.zeros(9), np.zeros(9), data["rho"], rng)
        for b in BETA:
            for m in MASKS:
                ef = ec if m == "current_paf_matched" else el
                for th in ("Nc>=1e9", "Nc>=1e10"):
                    sub = subs[(m, th)]
                    eps = ef if th == "Nc>=1e9" else ef[:, data["nested_idx"]]
                    rec, obs = c_record(sub, eps, b, 4000, 4000)
                    out["br"].append(dict(mask=m, threshold=th, beta=float(b), sigma=sigma, p_omni=float(rec["p_omni"]),
                                          calibrated_compatible=bool(rec["p_omni"] > .05),
                                          original_compatible=bool(rec["original_compatible"]),
                                          **{f"obs_{s}": float(obs[j]) for j, s in enumerate(CORE)}))
    # Stage 4 master baseline/deletion
    rng = np.random.default_rng(20270207)
    el, ec = s2._paired_noise(B_TOT, 9, sigma, np.zeros(9), np.zeros(9), data["rho"], rng)
    def store(key, b, rec):
        if key in _G["val_need"].get((_sigkey(sigma), round(float(b), 12)), set()):
            out["recs"][(key, round(float(b), 12), _sigkey(sigma))] = rec

    def row(family, key, sub, b, rec, obs, bc, bt, seed, design=None):
        ps = rec["ps_obs"]
        r = dict(family=family, dataset_key=key, design_id=design["design_id"] if design else "",
                 mask=design["mask"] if design else sub.get("mask", ""), threshold=design["threshold"] if design else sub.get("th", ""),
                 beta=float(b), sigma=sigma, seed_master=int(seed), p_omni=float(rec["p_omni"]),
                 calibrated_compatible=bool(rec["p_omni"] > .05), original_compatible=bool(rec["original_compatible"]),
                 min_p_s=float(np.min(ps)))
        for j, s in enumerate(CORE):
            r[f"obs_{s}"] = float(obs[j]); r[f"p_two_{s}"] = float(ps[j])
        vals = [float(x) for x in ps]; minv = min(vals)
        tie_n = int(sum(abs(v - minv) <= 1e-12 for v in vals))
        tied = "|".join(s for s, v in zip(CORE, vals) if abs(v - minv) <= 1e-12)
        r["n_stats_tied_at_min_p"] = tie_n; r["tied_min_p_stats"] = tied
        r["driving_stat_unique"] = bool(tie_n == 1)
        r["driving_stat"] = tied if tie_n > 1 else CORE[int(np.argmin(ps))]
        return r
    for b in BETA:
        for m in MASKS:
            ef = ec if m == "current_paf_matched" else el
            for th in ("Nc>=1e9", "Nc>=1e10"):
                sub = subs[(m, th)]; eps = ef if th == "Nc>=1e9" else ef[:, data["nested_idx"]]
                rec, obs = c_record(sub, eps, b, B_CAL, B_TEST)
                key = f"baseline_matched|{m}|{th}"; store(key, b, rec)
                r = row("baseline_matched", key, sub, b, rec, obs, B_CAL, B_TEST, 20270207)
                r["mask"] = m; r["threshold"] = th; out["base"].append(r)
    for d in des_defs():
        sub = dsubs[d["design_id"]]; m = d["mask"]; ef = ec if m == "current_paf_matched" else el
        keep = np.asarray([data["full"].index(x) for x in d["retained_species"]], int)
        eps = ef[:, keep]
        for b in BETA:
            rec, obs = c_record(sub, eps, b, B_CAL, B_TEST); store(d["design_id"], b, rec)
            r = row("deletion", d["design_id"], sub, b, rec, obs, B_CAL, B_TEST, 20270207, design=d)
            r["mask"] = m; r["threshold"] = d["threshold"]; out["dele"].append(r)
    # substitution
    rng = np.random.default_rng(20270208)
    els, _ = s2._paired_noise(B_TOT, 9, sigma, np.zeros(9), np.zeros(9), data["rho"], rng)
    for st in ("LL", "CL", "LC", "CC"):
        for th in ("Nc>=1e9", "Nc>=1e10"):
            sub = ssubs[(st, th, None)]; eps = els if th == "Nc>=1e9" else els[:, data["nested_idx"]]
            key = f"substitution|{st}|{th}"
            for b in BETA:
                rec, obs = c_record(sub, eps, b, B_CAL, B_TEST); store(key, b, rec)
                r = row("substitution", key, sub, b, rec, obs, B_CAL, B_TEST, 20270208)
                r["state"] = st; r["threshold"] = th; out["sub"].append(r)
    # obsvar sensitivity
    if any(abs(sigma - x) <= 1e-12 for x in (SIGMA_POOL, SIGMA_LEG, SIGMA_CUR)):
        z_obs = np.random.default_rng(20270210).standard_normal((B_TOT, 9))
        for osrc in ("L", "C"):
            ol = data["obs_full"]["legacy_primary"] if osrc == "L" else data["obs_full"]["current_paf_matched"]
            elo = els + z_obs * np.sqrt(np.asarray(ol, float))[None, :]
            for st in ("LL", "CL", "LC", "CC"):
                for th in ("Nc>=1e9", "Nc>=1e10"):
                    sub = ssubs[(st, th, osrc)]; eps = elo if th == "Nc>=1e9" else elo[:, data["nested_idx"]]
                    for b in (0.0, 0.075, 1.0):
                        rec, obs = c_record(sub, eps, b, B_CAL, B_TEST)
                        r = row("mask_obsvar_sensitivity", f"obsvar|{st}|{th}|{osrc}", sub, b, rec, obs,
                                B_CAL, B_TEST, 20270210)
                        r["state"] = st; r["threshold"] = th; r["obs_var_source"] = osrc; out["obs"].append(r)
    return out

def _ind_eps(data, B, sigma, seed):
    rng = np.random.default_rng(int(seed))
    return s2._paired_noise(int(B), 9, float(sigma), np.zeros(9), np.zeros(9), data["rho"], rng)


def _sim_key(sub, key, eps, beta):
    if key.startswith("substitution|"):
        _, st, th = key.split("|")
        e = eps["el"] if th == "Nc>=1e9" else eps["el"][:, data["nested_idx"]] if False else None
        # use passed data nested index via global? build from sub threshold
    return None


def c_apply(rec, stats):
    stats = np.asarray(stats, float)
    if stats.ndim == 1:
        stats = stats[None, :]
    ps = np.empty((stats.shape[0], 5))
    for j in range(5):
        ps[:, j], _ = c_emp2(rec["sorted_cal"][j], stats[:, j])
    M = np.min(ps, axis=1)
    return (1.0 + np.searchsorted(rec["test_M_sorted"], M, side="right")) / (len(rec["test_M_sorted"]) + 1.0)


def canon_hash(df, keys, cols, float_fmt="%.9g"):
    d = df[keys + cols].copy().sort_values(keys).reset_index(drop=True)
    pieces = []
    for c in keys + cols:
        if pd.api.types.is_float_dtype(d[c]):
            pieces.append(d[c].map(lambda x: "nan" if pd.isna(x) else float_fmt % float(x)).astype(str))
        else:
            pieces.append(d[c].astype(str))
    tab = pd.concat(pieces, axis=1)
    text = tab.to_csv(sep="\t", index=False, header=False, lineterminator="\n")
    return hashlib.sha256(text.encode()).hexdigest()


def _fixed(g, sigma):
    r = g[np.isclose(g["sigma"].to_numpy(float), float(sigma), atol=1e-9)]
    comp = r[r["calibrated_compatible"].astype(bool)].sort_values("beta")
    betas = comp["beta"].to_numpy(float)
    def has(x): return bool(np.any(np.isclose(betas, float(x), atol=1e-12)))
    return dict(n=int(len(comp)), betas="|".join(f"{float(x):g}" for x in sorted(betas)),
                nonempty=bool(len(comp) > 0), beta0=has(0.0),
                sp=bool(any(has(x) for x in SP_BETAS)), beta1=has(1.0))


def _free(g):
    comp = g[g["calibrated_compatible"].astype(bool)].sort_values(["beta", "sigma"])
    betas = comp["beta"].to_numpy(float); sigs = comp["sigma"].to_numpy(float)
    def hb(x): return bool(np.any(np.isclose(betas, float(x), atol=1e-12)))
    return dict(n=int(len(comp)), betas="|".join(f"{float(x):g}" for x in sorted(np.unique(betas))),
                sigmas="|".join(f"{float(x):g}" for x in sorted(np.unique(sigs))),
                nonempty=bool(len(comp) > 0), beta0=hb(0.0),
                sp=bool(any(hb(x) for x in SP_BETAS)), beta1=hb(1.0),
                bmin=float(betas.min()) if len(betas) else np.nan,
                bmax=float(betas.max()) if len(betas) else np.nan,
                smin=float(sigs.min()) if len(sigs) else np.nan,
                smax=float(sigs.max()) if len(sigs) else np.nan)


def _key8(fx, fr):
    return (fx["nonempty"], fx["beta0"], fx["sp"], fx["beta1"],
            fr["nonempty"], fr["beta0"], fr["sp"], fr["beta1"])


def _sigdict(state, th, rk, sub_df):
    g = sub_df[(sub_df["state"] == state) & (sub_df["threshold"] == th)]
    fr = _free(g)
    if rk == "free_scatter":
        fixed = None
    else:
        sig = {"pooled": SIGMA_POOL, "legacy_only": SIGMA_LEG, "current_only": SIGMA_CUR}[rk]
        fx = _fixed(g, sig); fixed = [fx["nonempty"], fx["beta0"], fx["sp"], fx["beta1"]]
    return json.dumps(dict(fixed=[bool(x) for x in fixed] if fixed is not None else None,
                           free=[fr["nonempty"], fr["beta0"], fr["sp"], fr["beta1"]],
                           free_betas=fr["betas"], free_sigmas=fr["sigmas"], free_n=int(fr["n"]),
                           free_beta_range=[None if not np.isfinite(fr["bmin"]) else float(fr["bmin"]),
                                            None if not np.isfinite(fr["bmax"]) else float(fr["bmax"])],
                           free_sigma_range=[None if not np.isfinite(fr["smin"]) else float(fr["smin"]),
                                             None if not np.isfinite(fr["smax"]) else float(fr["smax"])]), sort_keys=True)


def _fixed_sig_check(g, sigma):
    fx = _fixed(g, sigma)
    return json.dumps({"fixed_key_booleans": [bool(fx["nonempty"]), bool(fx["beta0"]),
                                              bool(fx["sp"]), bool(fx["beta1"])]}, sort_keys=True)


def _free_sig_check(g):
    fr = _free(g)
    return json.dumps(dict(fixed=None,
                           free=[bool(fr["nonempty"]), bool(fr["beta0"]), bool(fr["sp"]), bool(fr["beta1"])],
                           free_betas=fr["betas"], free_sigmas=fr["sigmas"], free_n=int(fr["n"]),
                           free_beta_range=[None if not np.isfinite(fr["bmin"]) else float(fr["bmin"]),
                                            None if not np.isfinite(fr["bmax"]) else float(fr["bmax"])],
                           free_sigma_range=[None if not np.isfinite(fr["smin"]) else float(fr["smin"]),
                                             None if not np.isfinite(fr["smax"]) else float(fr["smax"])]), sort_keys=True)


def _classify_check(sLL, sCC, sCL, sLC, conflict):
    if conflict:
        return "simulation_limited_or_unresolved", bool(sCL != sLC)
    order_dep = bool(sCL != sLC)
    if sLL == sCC:
        return "no_disagreement", order_dep
    if sCL == sCC and sLC == sLL:
        return "H_localized", order_dep
    if sLC == sCC and sCL == sLL:
        return "lower_reference_localized", order_dep
    if sCL != sLL and sLC != sLL and sCL != sCC and sLC != sCC and sCL != sLC:
        return "interaction_or_order_dependent", order_dep
    return "mixed_partial_attribution", order_dep


def _cell_conflicts(comp, bconf):
    if len(comp) == 0 or len(bconf) == 0:
        return 0, 0
    c = comp[["beta", "sigma"]].copy(); c["_b"] = c["beta"].round(12); c["_s"] = c["sigma"].round(12)
    b = bconf[["beta", "sigma", "confirmation_conflict"]].copy(); b["_b"] = b["beta"].round(12); b["_s"] = b["sigma"].round(12)
    m = c.merge(b[["_b", "_s", "confirmation_conflict"]], on=["_b", "_s"], how="left")
    m["confirmation_conflict"] = m["confirmation_conflict"].fillna(False).astype(bool)
    return int(len(m)), int(m["confirmation_conflict"].sum())


def _confirm_fixed_check(grid, sigma, cf_rows):
    rs = grid[np.isclose(grid["sigma"].astype(float), float(sigma), atol=1e-9)].copy()
    prim = set(round(float(x), 12) for x in rs.loc[rs["calibrated_compatible"].astype(bool), "beta"])
    if cf_rows is not None and len(cf_rows):
        cf = cf_rows[np.isclose(cf_rows["sigma"].astype(float), float(sigma), atol=1e-9)].copy()
    else:
        cf = pd.DataFrame(columns=["beta", "sigma", "primary_compatible", "confirm_compatible", "confirmation_conflict"])
    conf = set(prim); n_c2i = 0; n_i2c = 0
    for _, cr in cf.iterrows():
        b = round(float(cr["beta"]), 12); pc = bool(cr["primary_compatible"]); cc = bool(cr["confirm_compatible"])
        if bool(cr["confirmation_conflict"]):
            if pc and not cc: n_c2i += 1
            elif (not pc) and cc: n_i2c += 1
        if cc: conf.add(b)
        else: conf.discard(b)
    n_cells = int(len(cf)); n_conf = int(cf["confirmation_conflict"].sum()) if n_cells else 0
    status = "unconfirmed_no_draws" if n_cells == 0 else ("boundary_conflict" if n_conf > 0 else "confirmed_no_conflict")
    def has(x): return bool(any(abs(b - float(x)) <= 1e-12 for b in conf))
    return dict(confirmed_set=conf, confirmed_betas="|".join(f"{float(x):g}" for x in sorted(conf)),
                confirmed_n=len(conf), confirmed_nonempty=bool(len(conf) > 0), n_cells=n_cells, n_conf=n_conf,
                n_c2i=n_c2i, n_i2c=n_i2c, status=status, qualified=bool(n_cells > 0 and n_conf == 0),
                beta0=has(0.0), sp=bool(any(has(x) for x in SP_BETAS)), beta1=has(1.0))


def _confirm_free_check(grid, cf_rows):
    prim = set((round(float(r["beta"]), 12), round(float(r["sigma"]), 12)) for _, r in grid[grid["calibrated_compatible"].astype(bool)].iterrows())
    if cf_rows is not None and len(cf_rows):
        cf = cf_rows.copy()
    else:
        cf = pd.DataFrame(columns=["beta", "sigma", "primary_compatible", "confirm_compatible", "confirmation_conflict"])
    conf = set(prim); n_c2i = 0; n_i2c = 0
    for _, cr in cf.iterrows():
        k = (round(float(cr["beta"]), 12), round(float(cr["sigma"]), 12)); pc = bool(cr["primary_compatible"]); cc = bool(cr["confirm_compatible"])
        if bool(cr["confirmation_conflict"]):
            if pc and not cc: n_c2i += 1
            elif (not pc) and cc: n_i2c += 1
        if cc: conf.add(k)
        else: conf.discard(k)
    n_cells = int(len(cf)); n_conf = int(cf["confirmation_conflict"].sum()) if n_cells else 0
    status = "unconfirmed_no_draws" if n_cells == 0 else ("boundary_conflict" if n_conf > 0 else "confirmed_no_conflict")
    return dict(confirmed_n=len(conf), confirmed_nonempty=bool(len(conf) > 0), n_cells=n_cells, n_conf=n_conf,
                n_c2i=n_c2i, n_i2c=n_i2c, status=status, qualified=bool(n_cells > 0 and n_conf == 0))


def _norm_beta_str(x):
    return "" if pd.isna(x) or str(x) == "nan" else str(x)


def _key_changed(fx_d, fr_d, fx_b, fr_b):
    names = ["fixed_nonempty", "fixed_beta0", "fixed_sp", "fixed_beta1", "free_nonempty", "free_beta0", "free_sp", "free_beta1"]
    return [n for n, a, b in zip(names, _key8(fx_d, fr_d), _key8(fx_b, fr_b)) if bool(a) != bool(b)]


def main():
    # Basic protocol checks
    assert D["status"] == "frozen_before_new_outcome_analysis"
    for f in D["outputs_required"]:
        assert (OUT / f).exists() or f == "stage4_design.json", f
    data = load_indep()
    workers = int(os.environ.get("STAGE4_WORKERS", str(min(8, os.cpu_count() or 1))))
    results = []
    with ProcessPoolExecutor(max_workers=workers, initializer=init_check_worker) as ex:
        futs = [ex.submit(check_sigma, (si, float(s))) for si, s in enumerate(SIGMA4)]
        for f in as_completed(futs):
            results.append(f.result())

    def coll(name):
        return pd.DataFrame([r for res in results for r in res[name]])
    br = coll("br").sort_values(["mask", "threshold", "beta", "sigma"]).reset_index(drop=True)
    base = coll("base").sort_values(["mask", "threshold", "beta", "sigma"]).reset_index(drop=True)
    dele = coll("dele").sort_values(["design_id", "sigma", "beta"]).reset_index(drop=True)
    sub = coll("sub").sort_values(["state", "threshold", "sigma", "beta"]).reset_index(drop=True)
    obs = coll("obs").sort_values(["state", "threshold", "obs_var_source", "sigma", "beta"]).reset_index(drop=True)
    recs = {}
    for res in results:
        recs.update(res["recs"])
    # Compare baseline reproduction grid directly to Stage 3 audited grid
    s3 = pd.read_csv(ROOT / "analysis/plateau_joint_calibration_stage3/stage3_omnibus_grid.tsv", sep="\t")
    assert len(br) == 1824 and len(s3) == 1824
    for _d in (br, s3):
        _d["_k"] = _d["mask"] + "|" + _d["threshold"] + "|" + _d["beta"].round(12).astype(str) + "|" + _d["sigma"].round(12).astype(str)
    brm = br.merge(s3, on="_k", suffixes=("_new", "_old"), how="outer", indicator=True)
    assert len(brm) == 1824 and (brm["_merge"] == "both").all(), (len(brm), brm["_merge"].value_counts().to_dict())
    assert float(np.max(np.abs(brm["p_omni_new"] - brm["p_omni_old"]))) <= 1e-12
    for s in CORE:
        assert float(np.max(np.abs(brm[f"obs_{s}_new"] - brm[f"obs_{s}_old"]))) <= 1e-12
    assert (brm["calibrated_compatible_new"].astype(bool) == brm["calibrated_compatible_old"].astype(bool)).all()
    assert (brm["original_compatible_new"].astype(bool) == brm["original_compatible_old"].astype(bool)).all()
    # Compare all Stage 4 primary grid cells to stored TSV and canonical hashes
    grid_specs = [
        ("stage4_baseline_matched_grid.tsv", base, ["mask", "threshold", "beta", "sigma"], "baseline_matched"),
        ("stage4_deletion_grid.tsv", dele, ["design_id", "beta", "sigma"], "deletion"),
        ("stage4_mask_substitution_grid.tsv", sub, ["state", "threshold", "beta", "sigma"], "substitution"),
        ("stage4_mask_obsvar_sensitivity.tsv", obs, ["state", "threshold", "obs_var_source", "beta", "sigma"], "obsvar")]
    replay_hashes = {}
    for fn, rep, keys, label in grid_specs:
        saved = pd.read_csv(OUT / fn, sep="\t")
        rep_m = rep.copy(); sav_m = saved.copy()
        for k in keys:
            if k in ("beta", "sigma"):
                rep_m[k] = rep_m[k].round(12); sav_m[k] = sav_m[k].round(12)
        m = rep_m.merge(sav_m, on=keys, suffixes=("_r", "_s"), how="outer", indicator=True)
        assert (m["_merge"] == "both").all(), (fn, int((m["_merge"] != "both").sum()))
        assert float(np.max(np.abs(m["p_omni_r"].to_numpy(float) - m["p_omni_s"].to_numpy(float)))) <= 1e-12, fn
        assert (m["calibrated_compatible_r"].astype(bool) == m["calibrated_compatible_s"].astype(bool)).all(), fn
        for s in CORE:
            assert float(np.max(np.abs(m[f"obs_{s}_r"].to_numpy(float) - m[f"obs_{s}_s"].to_numpy(float)))) <= 1e-12, (fn, s)
        for c in ("n_stats_tied_at_min_p", "tied_min_p_stats", "driving_stat", "driving_stat_unique"):
            if c in rep_m.columns and c in sav_m.columns:
                assert (rep_m[c].astype(str).to_numpy() == sav_m[c].astype(str).to_numpy()).all(), (fn, c)
        # canonical hash over keys + p_omni + calibrated flag
        h_rep = canon_hash(rep, keys, ["p_omni", "calibrated_compatible"])
        h_sav = canon_hash(saved, keys, ["p_omni", "calibrated_compatible"])
        if h_rep != h_sav:
            # show first mismatching canonical row for diagnosis
            def _cs(df):
                d = df[keys + ["p_omni", "calibrated_compatible"]].copy().sort_values(keys).reset_index(drop=True)
                out = []
                for c in keys + ["p_omni", "calibrated_compatible"]:
                    if pd.api.types.is_float_dtype(d[c]):
                        out.append(d[c].map(lambda x: "nan" if pd.isna(x) else "%.9g" % float(x)).astype(str))
                    else:
                        out.append(d[c].astype(str))
                return pd.concat(out, axis=1)
            cr, cs = _cs(rep), _cs(saved)
            diff = (cr != cs).any(axis=1)
            print("HASH MISMATCH", fn, int(diff.sum()), h_rep, h_sav)
            print(cr[diff].head(5).to_string())
            print(cs[diff].head(5).to_string())
        assert h_rep == h_sav, fn
        replay_hashes[label] = h_rep
    # Confirmation replay
    conf_saved = pd.read_csv(OUT / "stage4_boundary_confirmation.tsv", sep="\t")
    # reconstruct confirmation set from replayed primary grids and old LOO cells
    ref_keys = {_sigkey(SIGMA_POOL), _sigkey(SIGMA_LEG), _sigkey(SIGMA_CUR)}
    allp = pd.concat([base.assign(family="baseline_matched"), dele.assign(family="deletion"), sub.assign(family="substitution")], ignore_index=True)
    allp["sigk"] = allp["sigma"].map(_sigkey)
    is_key_ref = allp["sigk"].isin(ref_keys) & allp["beta"].map(lambda b: any(abs(float(b) - x) <= 1e-12 for x in KEY_BETAS))
    in_bd_all = (allp["p_omni"] >= 0.025) & (allp["p_omni"] <= 0.075)
    cset = allp[is_key_ref | in_bd_all].copy()
    old = pd.read_csv(ROOT / "analysis/plateau_joint_calibration_stage3/stage3_influence_loo.tsv", sep="\t")
    # ensure old 56 cells included
    old_keys = set()
    for _, r in old.iterrows():
        old_keys.add((f"{r['mask']}|{r['threshold']}|{r['omitted_species']}", round(float(r["candidate_beta"]), 12)))
    have = set(zip(cset["dataset_key"].astype(str), cset["beta"].round(12)))
    assert old_keys.issubset(have), "old LOO fixed-candidate cells not all in confirmation set"
    ckeys_calc = set(zip(cset["dataset_key"].astype(str), cset["beta"].round(12), cset["sigma"].round(12)))
    ckeys_saved = set(zip(conf_saved["dataset_key"].astype(str), conf_saved["beta"].round(12), conf_saved["sigma"].round(12)))
    assert ckeys_calc == ckeys_saved and len(conf_saved) == len(cset) == len(ckeys_saved), (len(conf_saved), len(cset))
    conf_replay = []
    # parent data has nested idx; use local nested idx from full species
    nested_idx = np.array([data["full"].index(x) for x in data["nested"]], int)
    for _, r in conf_saved.iterrows():
        key = str(r["dataset_key"]); b = float(r["beta"]); sg = float(r["sigma"])
        subj = make_subset_for_key(data, key)
        seed = int(r["confirm_seed"])
        assert seed == cseed("stage4_confirm", key, b, sg)
        el, ec = _ind_eps(data, B_CONF + B_CONF_TEST, sg, seed)
        if key.startswith("substitution|"):
            _, st, th = key.split("|")
            eps = el if th == "Nc>=1e9" else el[:, nested_idx]
        elif key.startswith("baseline_matched|"):
            m, th = key.split("|")[1], key.split("|")[2]
            e0 = ec if m == "current_paf_matched" else el
            eps = e0 if th == "Nc>=1e9" else e0[:, nested_idx]
        else:
            m, th, sp = key.split("|")
            e0 = ec if m == "current_paf_matched" else el
            keep = np.array([data["full"].index(x) for x in subj["species"]], int)
            eps = e0[:, keep]
        rec, obsx = c_record(subj, eps, b, B_CONF, B_CONF_TEST)
        cp = float(rec["p_omni"]); cc = bool(cp > 0.05)
        ex = float(r["confirm_p_omni"]); pc = bool(r["primary_compatible"])
        assert abs(cp - ex) <= 1e-12, (key, b, sg, cp, ex)
        assert cc == bool(r["confirm_compatible"])
        assert bool(cc != pc) == bool(r["confirmation_conflict"])
        if any(abs(sg - rs) <= 1e-12 for rs in (SIGMA_POOL, SIGMA_LEG, SIGMA_CUR)):
            exp_role = "pooled" if abs(sg - SIGMA_POOL) <= 1e-12 else ("legacy_only" if abs(sg - SIGMA_LEG) <= 1e-12 else "current_only")
            exp_sigma_ref = True
        else:
            exp_role = "other"; exp_sigma_ref = False
        assert str(r["sigma_role"]) == exp_role, (key, b, sg, r["sigma_role"], exp_role)
        if "trigger_sigma_reference" in r.index:
            assert bool(r["trigger_sigma_reference"]) == exp_sigma_ref
        if "trigger_key_beta_reference" in r.index:
            assert bool(r["trigger_key_beta_reference"]) == bool(exp_sigma_ref and any(abs(b - kb) <= 1e-12 for kb in KEY_BETAS))
        # primary p from replayed grid
        pm = allp[(allp["dataset_key"].astype(str) == key) & (allp["beta"].round(12) == round(b, 12)) &
                  (allp["sigma"].round(12) == round(sg, 12))]
        assert len(pm) == 1 and abs(float(pm["p_omni"].iloc[0]) - float(r["primary_p_omni"])) <= 1e-12
        conf_replay.append((key, b, sg, cc))
    # Validation replay: use independently replayed calibration records and independent validation draws
    val_saved = pd.read_csv(OUT / "stage4_calibration_validation.tsv", sep="\t")
    assert len(val_saved) == 40 * 9
    settings = val_settings()
    val_rows = []
    for key in datasets():
        subj = make_subset_for_key(data, key)
        for tb, ts in settings:
            rk = (key, round(float(tb), 12), _sigkey(ts))
            assert rk in recs, ("missing replay validation record", rk)
            seed = cseed("stage4_validation", key, tb, ts)
            el, ec = _ind_eps(data, B_VAL, ts, seed)
            if key.startswith("substitution|"):
                _, st, th = key.split("|")
                eps = el if th == "Nc>=1e9" else el[:, nested_idx]
            elif key.startswith("baseline_matched|"):
                m, th = key.split("|")[1], key.split("|")[2]
                e0 = ec if m == "current_paf_matched" else el
                eps = e0 if th == "Nc>=1e9" else e0[:, nested_idx]
            else:
                m, th, sp = key.split("|")
                e0 = ec if m == "current_paf_matched" else el
                keep = np.array([data["full"].index(x) for x in subj["species"]], int)
                eps = e0[:, keep]
            Ya, H = c_sim(subj, eps, tb)
            st = c_stats(Ya, H, subj["X"], tb, subj["lower_h"])
            p = c_apply(recs[rk], st)
            rc = float(np.mean(p <= 0.05))
            sv = val_saved[(val_saved["dataset_key"] == key) & (val_saved["true_beta"].round(12) == round(float(tb), 12)) &
                           (val_saved["true_sigma"].round(12) == round(float(ts), 12))]
            assert len(sv) == 1, (key, tb, ts)
            assert abs(rc - float(sv["rejection_rate_calibrated"].iloc[0])) <= 1e-12, (key, tb, ts, rc, sv["rejection_rate_calibrated"].iloc[0])
            assert bool(abs(rc - .05) <= .02 + 1e-12) == bool(sv["size_tolerance_pass"].iloc[0])
            assert int(sv["seed_validation"].iloc[0]) == seed
            val_rows.append((key, tb, ts, rc))
    # Derived summary reconciliation checks
    regs = pd.read_csv(OUT / "stage4_deletion_regions.tsv", sep="\t")
    stab = pd.read_csv(OUT / "stage4_deletion_stability.tsv", sep="\t")
    priority = pd.read_csv(OUT / "stage4_measurement_priority.tsv", sep="\t")
    assert len(regs) == 28 and len(stab) == 28 and len(priority) == 28
    for d in des_defs():
        did = d["design_id"]; m = d["mask"]; th = d["threshold"]
        dg = dele[dele["design_id"] == did]; bg = base[(base["mask"] == m) & (base["threshold"] == th)]
        dfx_d = _fixed(dg, SIGMA_POOL); dfr_d = _free(dg); dfx_b = _fixed(bg, SIGMA_POOL); dfr_b = _free(bg)
        changed = _key_changed(dfx_d, dfr_d, dfx_b, dfr_b)
        rr = regs[regs["design_id"] == did].iloc[0]
        assert bool(rr["key_changed_primary"]) == bool(len(changed) > 0)
        assert int(rr["key_changed_count"]) == len(changed)
        assert str(rr["del_fixed_pooled_compatible_betas"]) in ("nan", dfx_d["betas"])
        cf = conf_saved[conf_saved["dataset_key"] == did]
        cfb = conf_saved[conf_saved["dataset_key"] == f"baseline_matched|{m}|{th}"]
        delconf = bool(len(cf) and cf["confirmation_conflict"].any())
        baseconf = bool(len(cfb) and cfb["confirmation_conflict"].any())
        conflict = bool(delconf or baseconf)
        scls = "simulation_limited_or_unresolved" if conflict else ("robust_change" if changed else "no_key_change")
        ss = stab[stab["design_id"] == did].iloc[0]
        assert str(ss["stability_class"]) == scls
        assert bool(ss["confirmation_conflict"]) == conflict
        assert bool(ss["deletion_confirmation_conflict"]) == delconf
        assert bool(ss["baseline_confirmation_conflict"]) == baseconf
        assert bool(ss["comparison_confirmation_conflict"]) == conflict
        assert int(ss["n_confirmed_cells"]) == len(cf) and int(ss["n_confirmation_conflicts"]) == int(cf["confirmation_conflict"].sum())
        assert int(ss["n_baseline_confirmed_cells"]) == len(cfb) and int(ss["n_baseline_confirmation_conflicts"]) == int(cfb["confirmation_conflict"].sum())
        cf_comp = pd.concat([cf, cfb], ignore_index=True) if len(cf) + len(cfb) else pd.DataFrame(columns=["sigma", "confirmation_conflict"])
        if len(cf_comp):
            is_ref_sig = cf_comp["sigma"].map(lambda x: any(abs(float(x) - rs) <= 1e-12 for rs in (SIGMA_POOL, SIGMA_LEG, SIGMA_CUR)))
            free_cf = cf_comp[~is_ref_sig]
        else:
            free_cf = cf_comp
        fconf = bool(len(free_cf) and free_cf["confirmation_conflict"].any())
        assert int(ss["n_free_scatter_confirmed_cells"]) == len(free_cf)
        assert int(ss["n_free_scatter_confirmation_conflicts"]) == (int(free_cf["confirmation_conflict"].sum()) if len(free_cf) else 0)
        assert bool(ss["free_scatter_boundary_conflict"]) == fconf
        assert str(ss["projection_status"]) == ("boundary_conflict" if fconf else "no_boundary_conflict_in_confirmed_window")
        is_ref_sig = lambda x: any(abs(float(x) - rs) <= 1e-12 for rs in (SIGMA_POOL, SIGMA_LEG, SIGMA_CUR))
        free_del = cf[~cf["sigma"].map(is_ref_sig)]
        free_base = cfb[~cfb["sigma"].map(is_ref_sig)]
        assert int(ss["n_deletion_free_scatter_confirmed_cells"]) == len(free_del)
        assert int(ss["n_deletion_free_scatter_confirmation_conflicts"]) == (int(free_del["confirmation_conflict"].sum()) if len(free_del) else 0)
        assert bool(ss["deletion_free_scatter_boundary_conflict"]) == bool(len(free_del) and free_del["confirmation_conflict"].any())
        assert int(ss["n_baseline_free_scatter_confirmed_cells"]) == len(free_base)
        assert int(ss["n_baseline_free_scatter_confirmation_conflicts"]) == (int(free_base["confirmation_conflict"].sum()) if len(free_base) else 0)
        assert bool(ss["baseline_free_scatter_boundary_conflict"]) == bool(len(free_base) and free_base["confirmation_conflict"].any())
        fcs_d = _confirm_fixed_check(dg, SIGMA_POOL, cf); fcs_b = _confirm_fixed_check(bg, SIGMA_POOL, cfb)
        assert _norm_beta_str(rr["del_confirmed_fixed_pooled_compatible_betas"]) == fcs_d["confirmed_betas"]
        assert int(rr["del_confirmed_fixed_pooled_n_compatible"]) == fcs_d["confirmed_n"]
        assert bool(rr["del_confirmed_fixed_pooled_nonempty"]) == fcs_d["confirmed_nonempty"]
        assert _norm_beta_str(rr["base_confirmed_fixed_pooled_compatible_betas"]) == fcs_b["confirmed_betas"]
        assert int(rr["base_confirmed_fixed_pooled_n_compatible"]) == fcs_b["confirmed_n"]
        assert bool(rr["base_confirmed_fixed_pooled_nonempty"]) == fcs_b["confirmed_nonempty"]
        assert bool(rr["confirmed_fixed_pooled_emptiness_changed"]) == bool(fcs_d["confirmed_nonempty"] != fcs_b["confirmed_nonempty"])
        assert bool(rr["confirmed_fixed_pooled_compatible_set_changed"]) == bool(fcs_d["confirmed_betas"] != fcs_b["confirmed_betas"])
        assert str(rr["del_fixed_pooled_confirmation_status"]) == fcs_d["status"]
        assert str(rr["base_fixed_pooled_confirmation_status"]) == fcs_b["status"]
        assert bool(ss["confirmed_fixed_pooled_emptiness_changed"]) == bool(fcs_d["confirmed_nonempty"] != fcs_b["confirmed_nonempty"])
    # Priority ordering recomputation
    tier = []
    for _, r in stab.iterrows():
        scls = str(r["stability_class"])
        tier.append(1 if scls == "robust_change" else (2 if scls == "simulation_limited_or_unresolved" else (3 if bool(r["projection_shift"]) else 4)))
    pri = stab.copy(); pri["priority_tier"] = tier
    pri = pri.sort_values(["priority_tier", "key_changed_count", "abs_free_count_change", "abs_fixed_beta_set_size_change", "design_id"],
                          ascending=[True, False, False, False, True]).reset_index(drop=True)
    assert list(priority["design_id"]) == list(pri["design_id"])
    assert list(priority["priority_rank"].astype(int)) == list(range(1, 29))
    # Reconciliation check
    rec_saved = pd.read_csv(OUT / "stage4_deletion_reconciliation.tsv", sep="\t")
    assert len(rec_saved) == 56 and int(rec_saved["old_flip"].sum()) == 13
    for _, r in old.iterrows():
        did = f"{r['mask']}|{r['threshold']}|{r['omitted_species']}"; b = float(r["candidate_beta"])
        dg = dele[dele["design_id"] == did]; bg = base[(base["mask"] == r["mask"]) & (base["threshold"] == r["threshold"])]
        drow = dg[(dg["beta"].round(12) == round(b, 12)) & (np.isclose(dg["sigma"], SIGMA_POOL, atol=1e-9))].iloc[0]
        brow = bg[(bg["beta"].round(12) == round(b, 12)) & (np.isclose(bg["sigma"], SIGMA_POOL, atol=1e-9))].iloc[0]
        sr = rec_saved[(rec_saved["design_id"] == did) & (rec_saved["candidate_beta"].round(12) == round(b, 12))].iloc[0]
        assert abs(float(sr["new_deletion_p_omni"]) - float(drow["p_omni"])) <= 1e-12
        assert abs(float(sr["new_matched_baseline_p_omni"]) - float(brow["p_omni"])) <= 1e-12
        assert bool(sr["old_flip"]) == bool(r["compatibility_flip"])
        newflipm = bool(bool(drow["calibrated_compatible"]) != bool(brow["calibrated_compatible"]))
        assert bool(sr["new_flip_vs_matched_baseline"]) == newflipm
        dfxd = _fixed(dg, SIGMA_POOL); dfrd = _free(dg); dfxb = _fixed(bg, SIGMA_POOL); dfrb = _free(bg)
        changed = _key_changed(dfxd, dfrd, dfxb, dfrb)
        proj_d = (dfxd["betas"], dfrd["n"], dfrd["betas"], dfrd["bmin"], dfrd["bmax"], dfrd["smin"], dfrd["smax"])
        proj_b = (dfxb["betas"], dfrb["n"], dfrb["betas"], dfrb["bmin"], dfrb["bmax"], dfrb["smin"], dfrb["smax"])
        def _peq(a, b):
            if isinstance(a, float) and isinstance(b, float) and np.isnan(a) and np.isnan(b): return True
            return a == b
        proj_changed = bool(any(not _peq(a, b) for a, b in zip(proj_d, proj_b)))
        old_flip = bool(r["compatibility_flip"])
        if old_flip and newflipm: rclass = "persisted_candidate_flip_with_region_change" if (changed or proj_changed) else "persisted_candidate_flip_no_region_change"
        elif old_flip and not newflipm: rclass = "old_candidate_flip_not_region_flip"
        elif (not old_flip) and newflipm: rclass = "new_candidate_flip_not_old"
        elif changed: rclass = "no_candidate_flip_fixed_key_changed"
        elif proj_changed: rclass = "no_candidate_flip_projection_changed"
        else: rclass = "no_candidate_flip_no_region_change"
        assert str(sr["reconciliation_class"]) == rclass, (did, b, sr["reconciliation_class"], rclass)
        assert bool(sr["region_key_changed"]) == bool(len(changed) > 0)
        assert bool(sr["region_projection_changed"]) == proj_changed
        assert int(sr["del_free_n_compatible"]) == dfrd["n"] and int(sr["base_free_n_compatible"]) == dfrb["n"]
        assert bool(sr["del_fixed_pooled_nonempty"]) == dfxd["nonempty"] and bool(sr["base_fixed_pooled_nonempty"]) == dfxb["nonempty"]
        cfb = conf_saved[conf_saved["dataset_key"] == f"baseline_matched|{r['mask']}|{r['threshold']}"]
        cfd = conf_saved[conf_saved["dataset_key"] == did]
        assert bool(sr["baseline_confirmation_conflict"]) == bool(len(cfb) and cfb["confirmation_conflict"].any())
        assert bool(sr["deletion_confirmation_conflict"]) == bool(len(cfd) and cfd["confirmation_conflict"].any())
        cfd_cand = conf_saved[(conf_saved["dataset_key"].astype(str) == did) & (conf_saved["beta"].round(12) == round(b, 12)) & (np.isclose(conf_saved["sigma"].astype(float), SIGMA_POOL, atol=1e-9))]
        cfb_cand = conf_saved[(conf_saved["dataset_key"].astype(str) == f"baseline_matched|{r['mask']}|{r['threshold']}") & (conf_saved["beta"].round(12) == round(b, 12)) & (np.isclose(conf_saved["sigma"].astype(float), SIGMA_POOL, atol=1e-9))]
        assert len(cfd_cand) == 1 and len(cfb_cand) == 1, (did, b)
        dc = bool(cfd_cand["confirm_compatible"].iloc[0]); bc = bool(cfb_cand["confirm_compatible"].iloc[0])
        assert bool(sr["deletion_confirm_compatible"]) == dc
        assert bool(sr["matched_baseline_confirm_compatible"]) == bc
        assert bool(sr["candidate_flip_persists_on_confirmation"]) == bool(dc != bc)
        fcs_d = _confirm_fixed_check(dg, SIGMA_POOL, cfd); fcs_b = _confirm_fixed_check(bg, SIGMA_POOL, cfb)
        assert bool(sr["confirmed_fixed_pooled_emptiness_changed"]) == bool(fcs_d["confirmed_nonempty"] != fcs_b["confirmed_nonempty"])
        assert _norm_beta_str(sr["del_confirmed_fixed_pooled_compatible_betas"]) == fcs_d["confirmed_betas"]
        assert _norm_beta_str(sr["base_confirmed_fixed_pooled_compatible_betas"]) == fcs_b["confirmed_betas"]
        assert bool(sr["del_confirmed_fixed_pooled_nonempty"]) == fcs_d["confirmed_nonempty"]
        assert bool(sr["base_confirmed_fixed_pooled_nonempty"]) == fcs_b["confirmed_nonempty"]
    # Mask reference summaries
    msum = pd.read_csv(OUT / "stage4_mask_reference_summary.tsv", sep="\t")
    mcal = pd.read_csv(OUT / "stage4_mask_reference_calibrations.tsv", sep="\t")
    mcom = pd.read_csv(OUT / "stage4_mask_common_absolute.tsv", sep="\t")
    assert len(msum) == 104 and len(mcal) == 12 and len(mcom) == 68
    for (m, th), g in base.groupby(["mask", "threshold"], sort=True):
        bkey = f"baseline_matched|{m}|{th}"
        bconf = conf_saved[conf_saved["dataset_key"] == bkey]
        fcs_free = _confirm_free_check(g, bconf)
        for sg in sorted(g["sigma"].unique()):
            rr = msum[(msum["mask"] == m) & (msum["threshold"] == th) & (np.isclose(msum["sigma"], sg, atol=1e-9))].iloc[0]
            fx = _fixed(g, float(sg))
            assert int(rr["fixed_n_compatible"]) == fx["n"]
            assert str(rr["fixed_compatible_betas"]) in ("nan", fx["betas"])
            assert bool(rr["fixed_beta0"]) == fx["beta0"] and bool(rr["fixed_beta1"]) == fx["beta1"]
            fcs = _confirm_fixed_check(g, float(sg), bconf)
            assert _norm_beta_str(rr["fixed_confirmed_compatible_betas"]) == fcs["confirmed_betas"]
            assert int(rr["fixed_confirmed_n_compatible"]) == fcs["confirmed_n"]
            assert bool(rr["fixed_confirmed_nonempty"]) == fcs["confirmed_nonempty"]
            assert bool(rr["fixed_confirmed_beta0"]) == fcs["beta0"]
            assert bool(rr["fixed_confirmed_small_positive"]) == fcs["sp"]
            assert bool(rr["fixed_confirmed_beta1"]) == fcs["beta1"]
            assert int(rr["n_fixed_confirmation_cells"]) == fcs["n_cells"]
            assert int(rr["n_fixed_confirmation_conflicts"]) == fcs["n_conf"]
            assert int(rr["n_fixed_conflict_cells_compat_to_incompat"]) == fcs["n_c2i"]
            assert int(rr["n_fixed_conflict_cells_incompat_to_compat"]) == fcs["n_i2c"]
            assert int(rr["n_fixed_compatible_conflict_cells"]) == fcs["n_c2i"]
            assert bool(rr["fixed_compatible_confirmation_conflict"]) == bool(fcs["n_c2i"] > 0)
            assert bool(rr["fixed_incompatible_confirmation_conflict"]) == bool(fcs["n_i2c"] > 0)
            assert bool(rr["fixed_any_confirmation_conflict"]) == bool(fcs["n_conf"] > 0)
            assert bool(rr["fixed_region_confirmation_qualified"]) == fcs["qualified"]
            assert str(rr["fixed_region_confirmation_status"]) == fcs["status"]
            assert int(rr["free_scatter_confirmed_n_compatible"]) == fcs_free["confirmed_n"]
            assert bool(rr["free_scatter_confirmed_nonempty"]) == fcs_free["confirmed_nonempty"]
            assert int(rr["n_free_scatter_confirmation_cells"]) == fcs_free["n_cells"]
            assert int(rr["n_free_scatter_confirmation_conflicts"]) == fcs_free["n_conf"]
            assert int(rr["n_free_scatter_conflict_cells_compat_to_incompat"]) == fcs_free["n_c2i"]
            assert int(rr["n_free_scatter_conflict_cells_incompat_to_compat"]) == fcs_free["n_i2c"]
            assert int(rr["n_free_scatter_compatible_conflict_cells"]) == fcs_free["n_c2i"]
            assert bool(rr["free_scatter_compatible_confirmation_conflict"]) == bool(fcs_free["n_c2i"] > 0)
            assert bool(rr["free_scatter_incompatible_confirmation_conflict"]) == bool(fcs_free["n_i2c"] > 0)
            assert bool(rr["free_scatter_any_confirmation_conflict"]) == bool(fcs_free["n_conf"] > 0)
            assert bool(rr["free_scatter_projection_confirmation_qualified"]) == fcs_free["qualified"]
            assert bool(rr["free_scatter_region_confirmation_qualified"]) == fcs_free["qualified"]
            assert str(rr["free_scatter_projection_status"]) == fcs_free["status"]
    # Substitution/attribution summaries and paths (fixed reference separated from free scatter)
    ssum = pd.read_csv(OUT / "stage4_mask_substitution_summary.tsv", sep="\t")
    att = pd.read_csv(OUT / "stage4_mask_attribution.tsv", sep="\t")
    paths = pd.read_csv(OUT / "stage4_mask_attribution_paths.tsv", sep="\t")
    assert len(ssum) == 8 and len(att) == 8 and len(paths) == 32
    ref_map = {"pooled": SIGMA_POOL, "legacy_only": SIGMA_LEG, "current_only": SIGMA_CUR}
    for th in ("Nc>=1e9", "Nc>=1e10"):
        free_sigs = {st: _free_sig_check(sub[(sub["state"] == st) & (sub["threshold"] == th)]) for st in ("LL", "CL", "LC", "CC")}
        cf_sub = conf_saved[(conf_saved["dataset_key"].str.startswith("substitution|")) & (conf_saved["threshold"] == th)] if len(conf_saved) else conf_saved
        free_conf = bool(len(cf_sub) and cf_sub["confirmation_conflict"].any())
        free_class, free_ord = _classify_check(free_sigs["LL"], free_sigs["CC"], free_sigs["CL"], free_sigs["LC"], free_conf)
        frow = att[(att["cohort"] == th) & (att["reference_calibration"] == "free_scatter")]
        assert len(frow) == 1
        frow = frow.iloc[0]
        assert str(frow["attribution_scope"]) == "free_scatter"
        assert str(frow["signature_kind"]) == "free_scatter_key_and_projections"
        assert str(frow["attribution_class"]) == free_class
        assert bool(frow["order_dependent"]) == free_ord
        assert bool(frow["confirmation_conflict"]) == free_conf
        assert str(frow["fixed_attribution_class"]) == "not_applicable"
        assert bool(frow["fixed_confirmation_conflict"]) is False
        for st in ("LL", "CL", "LC", "CC"):
            assert str(frow[f"signature_{st}"]) == free_sigs[st]
            assert str(frow[f"free_signature_{st}"]) == free_sigs[st]
        for rk, rsig in ref_map.items():
            row = att[(att["cohort"] == th) & (att["reference_calibration"] == rk)]
            assert len(row) == 1
            row = row.iloc[0]
            fixed_sigs = {st: _fixed_sig_check(sub[(sub["state"] == st) & (sub["threshold"] == th)], float(rsig))
                          for st in ("LL", "CL", "LC", "CC")}
            cfr = cf_sub[np.isclose(cf_sub["sigma"].astype(float), float(rsig), atol=1e-9)] if len(cf_sub) else cf_sub
            fconf = bool(len(cfr) and cfr["confirmation_conflict"].any())
            fclass, ford = _classify_check(fixed_sigs["LL"], fixed_sigs["CC"], fixed_sigs["CL"], fixed_sigs["LC"], fconf)
            assert str(row["attribution_scope"]) == "fixed_reference"
            assert str(row["signature_kind"]) == "fixed_key_indicators"
            assert str(row["attribution_class"]) == fclass
            assert str(row["fixed_attribution_class"]) == fclass
            assert bool(row["order_dependent"]) == ford
            assert bool(row["fixed_order_dependent"]) == ford
            assert bool(row["confirmation_conflict"]) == fconf
            assert bool(row["fixed_confirmation_conflict"]) == fconf
            assert str(row["free_scatter_attribution_class"]) == free_class
            assert bool(row["free_scatter_order_dependent"]) == free_ord
            assert bool(row["free_scatter_confirmation_conflict"]) == free_conf
            assert bool(row["LL_CC_differ"]) == bool(fixed_sigs["LL"] != fixed_sigs["CC"])
            for st in ("LL", "CL", "LC", "CC"):
                assert str(row[f"signature_{st}"]) == fixed_sigs[st]
                assert str(row[f"fixed_signature_{st}"]) == fixed_sigs[st]
                assert str(row[f"free_signature_{st}"]) == free_sigs[st]
        for scope, rk_sel in [(("fixed_reference", rk), rk) for rk in ref_map] + [(("free_scatter", "free_scatter"), "free_scatter")]:
            for path in ("H_first_forward", "lower_first_forward", "H_first_reverse", "lower_first_reverse"):
                pp = paths[(paths["cohort"] == th) & (paths["attribution_scope"] == scope[0]) &
                           (paths["reference_calibration"] == rk_sel) & (paths["path"] == path)]
                assert len(pp) == 1, (th, scope, path)
                pp = pp.iloc[0]
                sigs = free_sigs if scope[0] == "free_scatter" else {
                    st: _fixed_sig_check(sub[(sub["state"] == st) & (sub["threshold"] == th)], float(ref_map[rk_sel]))
                    for st in ("LL", "CL", "LC", "CC")}
                if scope[0] == "free_scatter":
                    cfl = free_conf; cls = free_class; od = free_ord
                else:
                    cfr = cf_sub[np.isclose(cf_sub["sigma"].astype(float), float(ref_map[rk_sel]), atol=1e-9)] if len(cf_sub) else cf_sub
                    cfl = bool(len(cfr) and cfr["confirmation_conflict"].any())
                    cls, od = _classify_check(sigs["LL"], sigs["CC"], sigs["CL"], sigs["LC"], cfl)
                for st in ("LL", "CL", "LC", "CC"):
                    assert str(pp[f"signature_{st}"]) == sigs[st]
                assert bool(pp["endpoint_equal"]) == bool(sigs["LL"] == sigs["CC"])
                assert bool(pp["order_dependent"]) == od
                assert bool(pp["confirmation_conflict"]) == cfl
    # Obsvar sensitivity merge/consistency with replayed zero-obs substitution grid
    obs_saved = pd.read_csv(OUT / "stage4_mask_obsvar_sensitivity.tsv", sep="\t")
    assert len(obs_saved) == 144
    for _, r in obs_saved.iterrows():
        z = sub[(sub["state"] == r["state"]) & (sub["threshold"] == r["threshold"]) & (sub["beta"].round(12) == round(float(r["beta"]), 12)) &
                (sub["sigma"].round(12) == round(float(r["sigma"]), 12))]
        assert len(z) == 1
        assert abs(float(r["zero_obs_p_omni"]) - float(z["p_omni"].iloc[0])) <= 1e-12
        assert bool(r["compatibility_flip_vs_zero"]) == bool(bool(r["calibrated_compatible"]) != bool(z["calibrated_compatible"].iloc[0]))
    # Inventory structural/difference checks
    inv = pd.read_csv(OUT / "stage4_mask_input_inventory.tsv", sep="\t")
    req_fields = {"H", "lower_h", "obs_var", "nc", "X", "clade", "log10_mu_clade", "n_win", "aligned", "sigma_ref_pooled", "sigma_ref_legacy_only", "sigma_ref_current_only", "rho_mask", "X0"}
    assert req_fields.issubset(set(inv["field"]))
    for f in ("H", "lower_h", "obs_var"):
        assert str(inv.loc[inv["field"] == f, "alignment_status"].iloc[0]) == "differs"
    for f in ("nc", "X", "clade", "log10_mu_clade"):
        r = inv[inv["field"] == f].iloc[0]
        assert int(r["n_full_differing"]) == 0 and int(r["n_nested_differing"]) == 0 and int(r["n_lower_differing"]) == 0
    # Validation JSON consistency and counts
    vj = json.loads((OUT / "stage4_validation.json").read_text())
    assert vj["baseline_reproduction_pass"] is True
    assert vj["n_deletion_grid_rows"] == len(dele) == 13832
    assert vj["n_substitution_grid_rows"] == len(sub) == 3952
    assert vj["n_confirmation_rows"] == len(conf_saved)
    assert vj["n_confirmation_conflicts"] == int(conf_saved["confirmation_conflict"].sum())
    assert vj["n_validation_rows"] == len(val_saved) == 360
    assert bool(vj["size_tolerance_pass"]) == bool(val_saved["size_tolerance_pass"].astype(bool).all())
    assert int(vj["n_validation_pass"]) == int(val_saved["size_tolerance_pass"].astype(bool).sum())
    assert int(vj["n_validation_fail"]) == int((~val_saved["size_tolerance_pass"].astype(bool)).sum())
    assert bool(vj["passes"]["baseline_reproduction"]) is True
    assert bool(vj["passes"]["deletion_coverage"]) is True
    assert bool(vj["passes"]["reconciliation_complete"]) is True
    assert int(vj["n_old_flips_confirmed_persist"]) == int(rec_saved["candidate_flip_persists_on_confirmation"].fillna(False).astype(bool).sum())
    assert int(vj["n_primary_fixed_pooled_emptiness_changes"]) == int((regs["del_fixed_pooled_nonempty"].astype(bool) != regs["base_fixed_pooled_nonempty"].astype(bool)).sum())
    assert int(vj["n_confirmed_fixed_pooled_emptiness_changes"]) == int(regs["confirmed_fixed_pooled_emptiness_changed"].astype(bool).sum())
    assert int(vj["n_current_full_primary_region_gains"]) == int(((regs["mask"] == "current_paf_matched") & (regs["threshold"] == "Nc>=1e9") & regs["del_fixed_pooled_nonempty"].astype(bool) & (~regs["base_fixed_pooled_nonempty"].astype(bool))).sum())
    assert int(vj["n_current_full_gains_confirmed_empty"]) == int(((regs["mask"] == "current_paf_matched") & (regs["threshold"] == "Nc>=1e9") & regs["del_fixed_pooled_nonempty"].astype(bool) & (~regs["base_fixed_pooled_nonempty"].astype(bool)) & (~regs["del_confirmed_fixed_pooled_nonempty"].astype(bool))).sum())
    # Clean checkout evidence if present: verify repo file hashes recorded in it
    ce = OUT / "clean_checkout_evidence.json"
    if ce.exists():
        ev = json.loads(ce.read_text())
        for rec in ev.get("file_hashes", []):
            fp = ROOT / rec["file"]
            assert fp.exists(), ("evidence file missing", rec["file"])
            h = hashlib.sha256(fp.read_bytes()).hexdigest()
            assert h == rec["repo_sha256"], (rec["file"], h, rec["repo_sha256"])
            assert h == rec["clean_sha256"], (rec["file"], h, rec["clean_sha256"])
    print(json.dumps(dict(status="Stage 4 mask-influence checks PASS", replayed=dict(baseline_repro=len(br), baseline_matched=len(base),
                    deletion=len(dele), substitution=len(sub), obsvar=len(obs), confirmation=len(conf_saved), validation=len(val_rows)),
                    canonical_hashes=replay_hashes, validation_failures=int((~val_saved["size_tolerance_pass"].astype(bool)).sum()),
                    confirmation_conflicts=int(conf_saved["confirmation_conflict"].sum())), indent=2))


if __name__ == "__main__":
    main()
