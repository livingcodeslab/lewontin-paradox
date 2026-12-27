#!/usr/bin/env python3
"""Stage 4 mask-influence and deletion-stability analysis (frozen protocol stage4_design.json)."""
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

# Load audited Stage 2 implementation as a library (no main side effects).
_spec = importlib.util.spec_from_file_location("stage2_run", ROOT / "analysis/plateau_level_matched_stage2/run.py")
s2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s2)

MASKS = tuple(D["species_and_input_alignment"]["masks"])
FULL_SPECIES = tuple(D["species_and_input_alignment"]["full_species_sorted"])
NESTED_SPECIES = tuple(D["species_and_input_alignment"]["nested_species_sorted"])
BETA_GRID = tuple(float(x) for x in D["model_and_statistics"]["beta_grid"])
SIGMA_GRID = tuple(float(x) for x in D["model_and_statistics"]["sigma_grid"]["stage4_sigma_grid_sorted"])
BETA3 = tuple(float(x) for x in json.loads((ROOT / "analysis/plateau_joint_calibration_stage3/stage3_design.json").read_text())["model"]["beta_grid"])
SIGMA3_RAW = json.loads((ROOT / "analysis/plateau_joint_calibration_stage3/stage3_design.json").read_text())["model"]
_s3v = {}
for x in list(SIGMA3_RAW["sigma_fixed"]) + [float(D["species_and_input_alignment"]["frozen_reference_parameters"]["sigma_ref_pooled"])] + [
        float(k) * float(D["species_and_input_alignment"]["frozen_reference_parameters"]["sigma_ref_pooled"])
        for k in SIGMA3_RAW["sigma_multipliers_of_sigma_ref"]]:
    _s3v.setdefault(round(float(x), 12), float(x))
SIGMA3 = tuple(_s3v[k] for k in sorted(_s3v))
assert len(SIGMA3) == 24 and len(SIGMA_GRID) == 26
REF_SIG = {k: float(v) for k, v in D["species_and_input_alignment"]["frozen_reference_parameters"].items() if k.startswith("sigma_ref")}
SIGMA_POOL = float(D["species_and_input_alignment"]["frozen_reference_parameters"]["sigma_ref_pooled"])
SIGMA_LEG = float(D["species_and_input_alignment"]["frozen_reference_parameters"]["sigma_ref_legacy_only"])
SIGMA_CUR = float(D["species_and_input_alignment"]["frozen_reference_parameters"]["sigma_ref_current_only"])
COMMON_ABS = tuple(float(x) for x in D["model_and_statistics"]["sigma_grid"]["common_absolute_sigma_values"])
KEY_BETAS = (0.0, 0.01, 0.025, 0.05, 0.075, 0.1, 1.0)
SP_BETAS = (0.01, 0.025, 0.05, 0.075, 0.1)
CORE = tuple(D["model_and_statistics"]["core_statistics"])
B_DEL_CAL = int(D["deletion_rescans"]["simulation_budget"]["B_cal"])
B_DEL_TEST = int(D["deletion_rescans"]["simulation_budget"]["B_test"])
B_TOTAL_DEL = B_DEL_CAL + B_DEL_TEST
B_CONF = int(D["boundary_confirmation"]["simulation_budget"]["B_cal"])
B_CONF_TEST = int(D["boundary_confirmation"]["simulation_budget"]["B_test"])
B_VAL = int(D["validation"]["B_val"])
SEED_DEL = 20270207
SEED_SUB = 20270208
SEED_OBSVAR = 20270210
SEED_PRIMARY_S3 = 20270103
B_S3_CAL = 4000
B_S3_TEST = 4000


def stable_seed(salt, dataset_key, beta, sigma):
    s = f"{salt}|{dataset_key}|{float(beta):.12g}|{float(sigma):.12g}"
    return int.from_bytes(hashlib.sha256(s.encode()).digest()[:8], "big") % 2147483647


def _nearest_sigma(vals, target):
    vals = list(vals)
    i = int(np.argmin(np.abs(np.asarray(vals, float) - float(target))))
    if abs(vals[i] - target) > 1e-8 * max(1.0, abs(target)):
        raise KeyError(f"sigma {target} not in grid")
    return float(vals[i])


def _sigkey(x):
    return round(float(x), 12)


def load_data():
    frames, mu_by_clade, muts_df, X0, inter_map = s2.load_inputs()
    ref = s2.reference_scatter(frames)
    rho = float(ref["rho_mask"]); sigma_ref = float(ref["sigma_ref"])
    muts = s2.mutation_scenarios(mu_by_clade, muts_df)
    full_species = frames["legacy_primary"][frames["legacy_primary"]["high_1e9"]].sort_values("species")["species"].astype(str).tolist()
    nested_species = frames["legacy_primary"][frames["legacy_primary"]["high_1e10"]].sort_values("species")["species"].astype(str).tolist()
    assert full_species == list(FULL_SPECIES), (full_species, list(FULL_SPECIES))
    assert nested_species == list(NESTED_SPECIES), (nested_species, list(NESTED_SPECIES))
    for m in MASKS:
        assert frames[m][frames[m]["high_1e9"]].sort_values("species")["species"].astype(str).tolist() == full_species
        assert frames[m][frames[m]["high_1e10"]].sort_values("species")["species"].astype(str).tolist() == nested_species
    nested_idx = np.array([full_species.index(sp) for sp in nested_species], dtype=int)
    lower_species = {m: frames[m].loc[frames[m]["lower_reference"], "species"].astype(str).sort_values().tolist() for m in MASKS}
    assert lower_species["legacy_primary"] == lower_species["current_paf_matched"] and len(lower_species["legacy_primary"]) == 63
    lower_h = {m: frames[m].loc[frames[m]["lower_reference"], "H"].to_numpy(float) for m in MASKS}
    obs_full = {m: frames[m][frames[m]["high_1e9"]].sort_values("species")["obs_var"].to_numpy(float) for m in MASKS}
    # Alignment checks across masks
    fl = frames["legacy_primary"][frames["legacy_primary"]["high_1e9"]].sort_values("species").reset_index(drop=True)
    fc = frames["current_paf_matched"][frames["current_paf_matched"]["high_1e9"]].sort_values("species").reset_index(drop=True)
    assert fl["species"].astype(str).tolist() == fc["species"].astype(str).tolist() == full_species
    for col in ("clade",):
        assert fl[col].astype(str).tolist() == fc[col].astype(str).tolist()
    for col in ("nc", "X", "X_minus_X0", "log10_mu_clade"):
        assert np.allclose(fl[col].to_numpy(float), fc[col].to_numpy(float), atol=1e-12, rtol=0)
    # Verify frozen reference parameters (recomputed vs protocol)
    assert abs(float(X0) - float(D["species_and_input_alignment"]["X0"])) <= 1e-12
    assert abs(rho - float(D["species_and_input_alignment"]["frozen_reference_parameters"]["rho_mask"])) <= 1e-12
    assert abs(sigma_ref - SIGMA_POOL) <= 1e-12
    assert abs(float(ref["sigma_ref_legacy"]) - SIGMA_LEG) <= 1e-12
    assert abs(float(ref["sigma_ref_current"]) - SIGMA_CUR) <= 1e-12
    assert all(0 < float(x) < 0.75 for x in fl["H"].to_numpy(float))
    return dict(frames=frames, ref=ref, rho=rho, sigma_ref=sigma_ref, muts=muts, X0=float(X0),
                full_species=full_species, nested_species=nested_species, nested_idx=nested_idx,
                lower_species=lower_species, lower_h=lower_h, obs_full=obs_full, mu_by_clade=mu_by_clade, muts_df=muts_df)


def _frame_full_sorted(data, mask):
    return data["frames"][mask][data["frames"][mask]["high_1e9"]].sort_values("species").reset_index(drop=True)


def subset_standard(data, mask, threshold, retained_species=None):
    full = _frame_full_sorted(data, mask)
    if retained_species is None:
        use = full if threshold == "Nc>=1e9" else full.iloc[data["nested_idx"]].reset_index(drop=True)
    else:
        mp = full.assign(_sp=full["species"].astype(str)).set_index("_sp")
        use = mp.loc[list(retained_species)].reset_index(drop=True)
    if list(use["species"].astype(str)) != list(retained_species if retained_species is not None else
            (full["species"].astype(str).tolist() if threshold == "Nc>=1e9" else data["nested_species"])):
        raise ValueError("species alignment failure constructing subset")
    clades = use["clade"].astype(str).to_numpy()
    logmu = use["log10_mu_clade"].to_numpy(float)
    X = use["X"].to_numpy(float); H = use["H"].to_numpy(float); Y = use["Y"].to_numpy(float)
    return dict(mask=mask, threshold=threshold, species=use["species"].astype(str).tolist(), clades=clades,
                X=X, Xc=X - data["X0"], Y_obs=Y, Y_adj_obs=Y - logmu, H_obs=H,
                logmu=logmu, obs_var=use["obs_var"].to_numpy(float), lower_h=data["lower_h"][mask])


def subset_state(data, state, threshold, obs_var_source=None):
    hs = state[0]; ls = state[1]
    hsrc = "legacy_primary" if hs == "L" else "current_paf_matched"
    lsrc = "legacy_primary" if ls == "L" else "current_paf_matched"
    base = _frame_full_sorted(data, "legacy_primary")
    full_sp = data["full_species"] if threshold == "Nc>=1e9" else data["nested_species"]
    use_base = base.assign(_sp=base["species"].astype(str)).set_index("_sp").loc[list(full_sp)].reset_index(drop=True)
    hframe = _frame_full_sorted(data, hsrc).assign(_sp=lambda x: x["species"].astype(str)).set_index("_sp").loc[list(full_sp)].reset_index(drop=True)
    # Use hframe rows in same order; sanity check X/clade/logmu alignment
    assert use_base["species"].astype(str).tolist() == hframe["species"].astype(str).tolist() == list(full_sp)
    for col in ("nc", "X", "log10_mu_clade"):
        assert np.allclose(use_base[col].to_numpy(float), hframe[col].to_numpy(float), atol=1e-12, rtol=0)
    assert use_base["clade"].astype(str).tolist() == hframe["clade"].astype(str).tolist()
    H = hframe["H"].to_numpy(float)
    ok = (H > 0) & (H < 0.75)
    assert ok.all()
    theta = H / (1.0 - (4.0 / 3.0) * H)
    Y = np.log10(theta / 4.0)
    logmu = use_base["log10_mu_clade"].to_numpy(float)
    X = use_base["X"].to_numpy(float)
    obs_var = use_base["obs_var"].to_numpy(float)
    if obs_var_source is not None:
        osrc = "legacy_primary" if obs_var_source == "L" else "current_paf_matched"
        of = _frame_full_sorted(data, osrc).assign(_sp=lambda x: x["species"].astype(str)).set_index("_sp").loc[list(full_sp)].reset_index(drop=True)
        obs_var = of["obs_var"].to_numpy(float)
    return dict(mask="state", threshold=threshold, state=state, species=list(full_sp),
                clades=use_base["clade"].astype(str).to_numpy(), X=X, Xc=X - data["X0"],
                Y_obs=Y, Y_adj_obs=Y - logmu, H_obs=H, logmu=logmu,
                obs_var=obs_var, lower_h=data["lower_h"][lsrc])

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


def simulate_from_eps(sub, eps_slice, true_beta):
    eps = np.asarray(eps_slice, float).copy()
    eps -= eps.mean(axis=1, keepdims=True)
    Xc = sub["Xc"]
    a_sim = float(np.mean(sub["Y_adj_obs"] - true_beta * Xc))
    Y_adj = a_sim + true_beta * Xc[None, :] + eps
    Y = Y_adj + sub["logmu"][None, :]
    theta = 4.0 * np.power(10.0, Y)
    H = theta / (1.0 + (4.0 / 3.0) * theta)
    return Y_adj, H


def record_for(sub, eps_slice, beta, b_cal, b_test):
    Yadj, H = simulate_from_eps(sub, eps_slice, float(beta))
    stats = core_stats_matrix(Yadj, H, sub["X"], float(beta), sub["lower_h"])
    obs = observed_stats_for(sub, float(beta))
    rec = build_calibration_record(stats[:b_cal], stats[b_cal:b_cal + b_test], obs)
    return rec, obs


def make_row(family, sub, beta, sigma, rec, obs, b_cal, b_test, seed, design=None, dataset_key=None, sigma_index=None):
    ps = rec["ps_obs"]; F = rec["F_obs"]
    row = dict(
        family=family, dataset_key=dataset_key, design_id=design["design_id"] if design else "",
        mask=(design["mask"] if design else sub.get("mask", "")),
        threshold=(design["threshold"] if design else sub.get("threshold", "")),
        cohort_role=(design["cohort_role"] if design else ("nested" if sub.get("threshold") == "Nc>=1e10" else "full")),
        omitted_species=(design["omitted_species"] if design else ""),
        state=sub.get("state", ""), H_source=(sub.get("state", " ")[0] if sub.get("state", "") else ""),
        lower_h_source=(sub.get("state", " ")[1] if sub.get("state", "") else ""),
        n_remaining=len(sub["species"]), beta=float(beta), sigma=float(sigma), sigma_index=sigma_index,
        seed_master=int(seed), B_cal=int(b_cal), B_test=int(b_test),
        p_omni=float(rec["p_omni"]),
        p_omni_mcse=float(math.sqrt(rec["p_omni"] * (1.0 - rec["p_omni"]) / (b_test + 1.0))),
        calibrated_compatible=bool(rec["p_omni"] > 0.05),
        original_compatible=bool(rec["original_compatible"]),
        M_obs=float(rec["M_obs"]), min_p_s=float(np.min(ps)),
        note="Stage 4 calibrated omnibus; shared location refit; paired/matched innovations; region compatibility not composite-model adequacy")
    vals = [float(x) for x in ps]; minv = min(vals)
    tie_n = int(sum(abs(v - minv) <= 1e-12 for v in vals))
    tied = "|".join(s for s, v in zip(CORE, vals) if abs(v - minv) <= 1e-12)
    row["n_stats_tied_at_min_p"] = tie_n
    row["tied_min_p_stats"] = tied
    row["driving_stat_unique"] = bool(tie_n == 1)
    row["driving_stat"] = tied if tie_n > 1 else CORE[int(np.argmin(ps))]
    for j, s in enumerate(CORE):
        row[f"obs_{s}"] = float(obs[j])
        row[f"cal_median_{s}"] = float(rec["med"][j])
        row[f"p_low_{s}"] = float(F[j])
        row[f"p_high_{s}"] = float(1.0 - F[j])
        row[f"p_two_{s}"] = float(ps[j])
        row[f"direction_{s}"] = "above" if obs[j] > rec["med"][j] else "below"
    return row


def design_defs():
    return list(D["deletion_rescans"]["designs"])


def dataset_registry():
    reg = {}
    for d in design_defs():
        reg[d["design_id"]] = dict(family="deletion", mask=d["mask"], threshold=d["threshold"],
                                   species=list(d["retained_species"]), design=d)
    for state in ("LL", "CL", "LC", "CC"):
        for th in ("Nc>=1e9", "Nc>=1e10"):
            key = f"substitution|{state}|{th}"
            reg[key] = dict(family="substitution", state=state, threshold=th,
                            species=list(FULL_SPECIES if th == "Nc>=1e9" else NESTED_SPECIES))
    for m in MASKS:
        for th in ("Nc>=1e9", "Nc>=1e10"):
            key = f"baseline_matched|{m}|{th}"
            reg[key] = dict(family="baseline_matched", mask=m, threshold=th,
                            species=list(FULL_SPECIES if th == "Nc>=1e9" else NESTED_SPECIES))
    return reg


def validation_settings_for_dataset(key, reg, grid_sigmas):
    """9 frozen null settings per dataset: 7 betas at pooled sigma_ref + beta=0 at 0.5x/1.5x sigma_ref."""
    sr = SIGMA_POOL
    s_lo = _nearest_sigma(grid_sigmas, 0.5 * sr)
    s_hi = _nearest_sigma(grid_sigmas, 1.5 * sr)
    out = []
    for b in [0.0, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0]:
        out.append((float(b), float(sr)))
    out.append((0.0, float(s_lo)))
    out.append((0.0, float(s_hi)))
    return out


def _validation_need():
    reg = dataset_registry()
    need = {}
    for key in reg:
        for b, s in validation_settings_for_dataset(key, reg, SIGMA_GRID):
            need.setdefault((_sigkey(s), round(float(b), 12)), set()).add(key)
    return need


def _paired_full(data, B, sigma, obs_leg=None, obs_cur=None, rng=None):
    if rng is None:
        rng = np.random.default_rng(0)
    ol = np.zeros(9) if obs_leg is None else np.asarray(obs_leg, float)
    oc = np.zeros(9) if obs_cur is None else np.asarray(obs_cur, float)
    return s2._paired_noise(int(B), 9, float(sigma), ol, oc, data["rho"], rng)


_G = {}


def _init_worker():
    data = load_data()
    reg = dataset_registry()
    _G["data"] = data
    _G["reg"] = reg
    _G["val_need"] = _validation_need()
    # Cache standard subsets
    subs = {}
    for m in MASKS:
        for th in ("Nc>=1e9", "Nc>=1e10"):
            subs[(m, th)] = subset_standard(data, m, th, None)
    _G["subs"] = subs
    # Cache deletion and substitution subsets
    dsubs = {}
    for d in design_defs():
        dsubs[d["design_id"]] = subset_standard(data, d["mask"], d["threshold"], d["retained_species"])
    _G["dsubs"] = dsubs
    ssubs = {}
    for st in ("LL", "CL", "LC", "CC"):
        for th in ("Nc>=1e9", "Nc>=1e10"):
            ssubs[(st, th)] = subset_state(data, st, th)
            for ov in ("L", "C"):
                ssubs[(st, th, ov)] = subset_state(data, st, th, obs_var_source=ov)
    _G["ssubs"] = ssubs


def process_sigma(args):
    si, sigma = args
    data = _G["data"]; reg = _G["reg"]; val_need = _G["val_need"]
    subs = _G["subs"]; dsubs = _G["dsubs"]; ssubs = _G["ssubs"]
    sigma = float(sigma)
    out = dict(baseline_repro=[], baseline_matched=[], deletion=[], substitution=[], obsvar=[], val_records={})

    def maybe_store(key, beta, rec):
        k = (_sigkey(sigma), round(float(beta), 12))
        if key in val_need.get(k, set()):
            out["val_records"][(key, round(float(beta), 12), _sigkey(sigma))] = rec

    # 1. Audited Stage 3 baseline reproduction (exact frozen parameters)
    if any(abs(sigma - s3) <= 1e-12 for s3 in SIGMA3):
        si3 = [i for i, s3 in enumerate(SIGMA3) if abs(sigma - s3) <= 1e-12][0]
        seed3 = int(SEED_PRIMARY_S3 + 1000 * si3)
        rng = np.random.default_rng(seed3)
        el, ec = _paired_full(data, B_S3_CAL + B_S3_TEST, sigma, rng=rng)
        for beta in BETA3:
            for mask in MASKS:
                efull = ec if mask == "current_paf_matched" else el
                for th in ("Nc>=1e9", "Nc>=1e10"):
                    sub = subs[(mask, th)]
                    idx = None if th == "Nc>=1e9" else data["nested_idx"]
                    eps = efull if idx is None else efull[:, np.asarray(idx, int)]
                    rec, obs = record_for(sub, eps, beta, B_S3_CAL, B_S3_TEST)
                    row = make_row("baseline_reproduction", sub, beta, sigma, rec, obs,
                                   B_S3_CAL, B_S3_TEST, seed3, design=None,
                                   dataset_key=f"baseline_reproduction|{mask}|{th}", sigma_index=si)
                    row["mask"] = mask; row["threshold"] = th
                    out["baseline_repro"].append(row)

    # 2. Stage 4 master deletion/baseline innovations
    rng = np.random.default_rng(int(SEED_DEL))
    el, ec = _paired_full(data, B_TOTAL_DEL, sigma, rng=rng)
    for beta in BETA_GRID:
        for mask in MASKS:
            efull = ec if mask == "current_paf_matched" else el
            for th in ("Nc>=1e9", "Nc>=1e10"):
                sub = subs[(mask, th)]
                idx = None if th == "Nc>=1e9" else data["nested_idx"]
                eps = efull if idx is None else efull[:, np.asarray(idx, int)]
                rec, obs = record_for(sub, eps, beta, B_DEL_CAL, B_DEL_TEST)
                key = f"baseline_matched|{mask}|{th}"
                maybe_store(key, beta, rec)
                row = make_row("baseline_matched", sub, beta, sigma, rec, obs, B_DEL_CAL, B_DEL_TEST,
                               int(SEED_DEL), design=None, dataset_key=key, sigma_index=si)
                row["mask"] = mask; row["threshold"] = th
                out["baseline_matched"].append(row)
    # Deletion designs
    for d in design_defs():
        sub = dsubs[d["design_id"]]
        mask = d["mask"]; th = d["threshold"]
        efull = ec if mask == "current_paf_matched" else el
        keep_idx = [data["full_species"].index(sp) for sp in d["retained_species"]]
        eps_source = efull[:, np.asarray(keep_idx, int)]
        for beta in BETA_GRID:
            rec, obs = record_for(sub, eps_source, beta, B_DEL_CAL, B_DEL_TEST)
            maybe_store(d["design_id"], beta, rec)
            row = make_row("deletion", sub, beta, sigma, rec, obs, B_DEL_CAL, B_DEL_TEST,
                           int(SEED_DEL), design=d, dataset_key=d["design_id"], sigma_index=si)
            row["mask"] = mask; row["threshold"] = th; row["cohort_role"] = d["cohort_role"]
            out["deletion"].append(row)

    # 3. Substitution states: canonical first paired component, matched across all states/cohorts
    rng = np.random.default_rng(int(SEED_SUB))
    el_s, _ = _paired_full(data, B_TOTAL_DEL, sigma, rng=rng)
    for state in ("LL", "CL", "LC", "CC"):
        for th in ("Nc>=1e9", "Nc>=1e10"):
            sub = ssubs[(state, th)]
            idx = None if th == "Nc>=1e9" else np.asarray(data["nested_idx"], int)
            eps_source = el_s if idx is None else el_s[:, idx]
            key = f"substitution|{state}|{th}"
            for beta in BETA_GRID:
                rec, obs = record_for(sub, eps_source, beta, B_DEL_CAL, B_DEL_TEST)
                maybe_store(key, beta, rec)
                row = make_row("substitution", sub, beta, sigma, rec, obs, B_DEL_CAL, B_DEL_TEST,
                               int(SEED_SUB), design=None, dataset_key=key, sigma_index=si)
                row["state"] = state; row["H_source"] = state[0]; row["lower_h_source"] = state[1]
                row["threshold"] = th
                out["substitution"].append(row)

    # 4. Observation-variance substitution sensitivity only at three reference calibrations
    ref_sigs = {_sigkey(SIGMA_POOL), _sigkey(SIGMA_LEG), _sigkey(SIGMA_CUR)}
    if _sigkey(sigma) in ref_sigs:
        # Matched observation-variance comparison: same base canonical innovations as the
        # zero-observation substitution grid, plus standardized observation-noise draws
        # held fixed across sigma and obs_var source (fixed seed). This isolates obs_var
        # and sigma effects instead of changing the base innovation stream.
        z_obs = np.random.default_rng(int(SEED_OBSVAR)).standard_normal((B_TOTAL_DEL, 9))
        for obs_src in ("L", "C"):
            ol = data["obs_full"]["legacy_primary"] if obs_src == "L" else data["obs_full"]["current_paf_matched"]
            el_o = el_s + z_obs * np.sqrt(np.asarray(ol, float))[None, :]
            for state in ("LL", "CL", "LC", "CC"):
                for th in ("Nc>=1e9", "Nc>=1e10"):
                    sub = ssubs[(state, th, obs_src)]
                    idx = None if th == "Nc>=1e9" else np.asarray(data["nested_idx"], int)
                    eps_source = el_o if idx is None else el_o[:, idx]
                    for beta in (0.0, 0.075, 1.0):
                        rec, obs = record_for(sub, eps_source, beta, B_DEL_CAL, B_DEL_TEST)
                        row = make_row("mask_obsvar_sensitivity", sub, beta, sigma, rec, obs,
                                       B_DEL_CAL, B_DEL_TEST, int(SEED_OBSVAR),
                                       design=None, dataset_key=f"obsvar|{state}|{th}|{obs_src}", sigma_index=si)
                        row["seed_base_innovation"] = int(SEED_SUB)
                        row["seed_observation_noise"] = int(SEED_OBSVAR)
                        row["state"] = state; row["H_source"] = state[0]; row["lower_h_source"] = state[1]
                        row["obs_var_source"] = obs_src; row["threshold"] = th
                        out["obsvar"].append(row)
    return out

def apply_calibration_record(rec, stats):
    stats = np.asarray(stats, float)
    if stats.ndim == 1:
        stats = stats[None, :]
    ps = np.empty((stats.shape[0], 5))
    for j in range(5):
        ps[:, j], _ = empirical_p_two(rec["sorted_cal"][j], stats[:, j])
    M = np.min(ps, axis=1)
    p = (1.0 + np.searchsorted(rec["test_M_sorted"], M, side="right")) / (len(rec["test_M_sorted"]) + 1.0)
    return p


def _get_subset_for_key(data, key):
    m = key.split("|")
    if key.startswith("baseline_matched|"):
        mask, th = key.split("|")[1], key.split("|")[2]
        return subset_standard(data, mask, th, None), dict(mask=mask, threshold=th, family="baseline_matched")
    if key.startswith("substitution|"):
        _, state, th = key.split("|")
        return subset_state(data, state, th), dict(state=state, threshold=th, family="substitution")
    # deletion design id: mask|threshold|species
    mask, th, sp = key.split("|")
    d = [x for x in design_defs() if x["design_id"] == key][0]
    return subset_standard(data, mask, th, d["retained_species"]), dict(mask=mask, threshold=th, family="deletion", design=d)


def _simulate_for_key_eps(data, key, subset, eps_full, beta, is_confirm=False, val_rng=None):
    """Return simulated Yadj,H for a dataset key from an independent full-nine paired draw."""
    if key.startswith("substitution|"):
        _, state, th = key.split("|")
        idx = None if th == "Nc>=1e9" else np.asarray(data["nested_idx"], int)
        e0 = eps_full["el"]
        eps = e0 if idx is None else e0[:, idx]
        return simulate_from_eps(subset, eps, float(beta))
    if key.startswith("baseline_matched|"):
        mask, th = key.split("|")[1], key.split("|")[2]
        efull = eps_full["ec"] if mask == "current_paf_matched" else eps_full["el"]
        idx = None if th == "Nc>=1e9" else np.asarray(data["nested_idx"], int)
        eps = efull if idx is None else efull[:, idx]
        return simulate_from_eps(subset, eps, float(beta))
    mask, th, sp = key.split("|")
    efull = eps_full["ec"] if mask == "current_paf_matched" else eps_full["el"]
    keep_idx = [data["full_species"].index(x) for x in subset["species"]]
    eps = efull[:, np.asarray(keep_idx, int)]
    return simulate_from_eps(subset, eps, float(beta))


def _independent_full_eps(data, B, sigma, seed):
    rng = np.random.default_rng(int(seed))
    el, ec = _paired_full(data, B, sigma, rng=rng)
    return {"el": el, "ec": ec}


def run_confirmation(data, primary_rows):
    """Independently confirm frozen boundary/key cells."""
    ref_keys = {_sigkey(SIGMA_POOL), _sigkey(SIGMA_LEG), _sigkey(SIGMA_CUR)}
    fams = ("baseline_matched", "deletion", "substitution")
    df = primary_rows[primary_rows["family"].isin(fams)].copy()
    df["sigk"] = df["sigma"].map(_sigkey)
    # Frozen reference key-beta cells plus ALL boundary-window cells across the full
    # Stage 4 free-scatter grid (post-audit supplemental confirmation).
    is_key_beta_ref = df["sigk"].isin(ref_keys) & df["beta"].map(lambda b: any(abs(float(b) - kb) <= 1e-12 for kb in KEY_BETAS))
    in_boundary_all = (df["p_omni"] >= 0.025) & (df["p_omni"] <= 0.075)
    conf = df[is_key_beta_ref | in_boundary_all].copy()
    # Explicitly include every previous 56 LOO fixed-candidate cell (all at pooled sigma in deletion grid)
    old_loo = pd.read_csv(ROOT / "analysis/plateau_joint_calibration_stage3/stage3_influence_loo.tsv", sep="\t")
    extra_keys = set()
    for _, r in old_loo.iterrows():
        did = f"{r['mask']}|{r['threshold']}|{r['omitted_species']}"
        extra_keys.add((did, round(float(r["candidate_beta"]), 12)))
    have = set(zip(conf["dataset_key"].astype(str), conf["beta"].round(12)))
    add_mask = []
    for did, b in extra_keys:
        if (did, b) not in have:
            add_mask.append((did, b))
    if add_mask:
        add_rows = df[(df["family"] == "deletion") & (df["sigk"].map(lambda x: abs(x - SIGMA_POOL) <= 1e-12))]
        sel = []
        for did, b in add_mask:
            sub = add_rows[(add_rows["dataset_key"] == did) & (add_rows["beta"].round(12) == b)]
            if len(sub) != 1:
                raise RuntimeError(f"missing old LOO cell {did} beta={b}")
            sel.append(sub.iloc[0])
        if sel:
            extra_df = pd.DataFrame(sel)
            conf = pd.concat([conf, extra_df], ignore_index=True)
    conf = conf.drop_duplicates(["dataset_key", "beta", "sigma"]).reset_index(drop=True)
    rows = []
    for _, r in conf.iterrows():
        key = str(r["dataset_key"]); beta = float(r["beta"]); sigma = float(r["sigma"])
        subset, meta = _get_subset_for_key(data, key)
        seed = stable_seed("stage4_confirm", key, beta, sigma)
        eps = _independent_full_eps(data, B_CONF + B_CONF_TEST, sigma, seed)
        Yadj, H = _simulate_for_key_eps(data, key, subset, eps, beta)
        stats = core_stats_matrix(Yadj, H, subset["X"], beta, subset["lower_h"])
        obs = observed_stats_for(subset, beta)
        rec = build_calibration_record(stats[:B_CONF], stats[B_CONF:B_CONF + B_CONF_TEST], obs)
        cp = float(rec["p_omni"]); cc = bool(cp > 0.05)
        pc = bool(r["calibrated_compatible"])
        rows.append(dict(
            dataset_key=key, family=str(r["family"]), mask=str(r["mask"]), threshold=str(r["threshold"]),
            design_id=str(r["design_id"]), omitted_species=str(r["omitted_species"]), state=str(r["state"]),
            beta=beta, sigma=sigma, sigma_role=("pooled" if abs(sigma - SIGMA_POOL) <= 1e-12 else
                                                 ("legacy_only" if abs(sigma - SIGMA_LEG) <= 1e-12 else
                                                  ("current_only" if abs(sigma - SIGMA_CUR) <= 1e-12 else "other"))),
            primary_p_omni=float(r["p_omni"]), primary_mcse=float(r["p_omni_mcse"]),
            primary_compatible=pc, confirm_seed=int(seed), B_cal=B_CONF, B_test=B_CONF_TEST,
            confirm_p_omni=cp, confirm_mcse=float(math.sqrt(cp * (1.0 - cp) / (B_CONF_TEST + 1.0))),
            confirm_compatible=cc, delta_p=float(cp - float(r["p_omni"])),
            confirmation_conflict=bool(cc != pc),
            trigger_key_beta=bool(any(abs(beta - kb) <= 1e-12 for kb in KEY_BETAS)),
            trigger_key_beta_reference=bool(any(abs(beta - kb) <= 1e-12 for kb in KEY_BETAS) and
                                            any(abs(float(r["sigma"]) - x) <= 1e-12 for x in ref_keys)),
            trigger_boundary=bool(0.025 <= float(r["p_omni"]) <= 0.075),
            trigger_sigma_reference=bool(any(abs(float(r["sigma"]) - x) <= 1e-12 for x in ref_keys)),
            note="independent fresh innovations at frozen B_cal=B_test=4000; all boundary-window cells across full sigma grid plus reference key-beta cells confirmed; conflict if confirm_compatible != primary_compatible"))
    return pd.DataFrame(rows)


def run_validation(data, val_records, reg):
    rows = []
    settings = validation_settings_for_dataset(None, reg, SIGMA_GRID)
    for key in reg:
        subset, meta = _get_subset_for_key(data, key)
        for tb, ts in settings:
            rec_key = (key, round(float(tb), 12), _sigkey(ts))
            if rec_key not in val_records:
                raise RuntimeError(f"missing validation calibration record {rec_key}")
            rec = val_records[rec_key]
            seed = stable_seed("stage4_validation", key, tb, ts)
            eps = _independent_full_eps(data, B_VAL, ts, seed)
            # simulate true cohort at true (beta,sigma)
            if key.startswith("substitution|"):
                _, state, th = key.split("|")
                idx = None if th == "Nc>=1e9" else np.asarray(data["nested_idx"], int)
                es = eps["el"] if idx is None else eps["el"][:, idx]
                Yadj, H = simulate_from_eps(subset, es, float(tb))
            elif key.startswith("baseline_matched|"):
                mask, th = key.split("|")[1], key.split("|")[2]
                es = eps["ec"] if mask == "current_paf_matched" else eps["el"]
                idx = None if th == "Nc>=1e9" else np.asarray(data["nested_idx"], int)
                es = es if idx is None else es[:, idx]
                Yadj, H = simulate_from_eps(subset, es, float(tb))
            else:
                mask, th, sp = key.split("|")
                es = eps["ec"] if mask == "current_paf_matched" else eps["el"]
                keep = np.asarray([data["full_species"].index(x) for x in subset["species"]], int)
                es = es[:, keep]
                Yadj, H = simulate_from_eps(subset, es, float(tb))
            stats = core_stats_matrix(Yadj, H, subset["X"], float(tb), subset["lower_h"])
            p = apply_calibration_record(rec, stats)
            rc = float(np.mean(p <= 0.05))
            mc = float(math.sqrt(rc * (1.0 - rc) / (B_VAL + 1.0)))
            rows.append(dict(
                dataset_key=key, family=meta["family"], mask=meta.get("mask", ""), threshold=meta.get("threshold", ""),
                state=meta.get("state", ""), design_id=meta.get("design", {}).get("design_id", ""),
                omitted_species=meta.get("design", {}).get("omitted_species", ""),
                true_beta=float(tb), true_sigma=float(ts), candidate_beta=float(tb), candidate_sigma=float(ts),
                B_val=B_VAL, seed_validation=int(seed), rejection_rate_calibrated=rc, mcse_calibrated=mc,
                joint_compatible_rate_calibrated=float(1.0 - rc),
                size_tolerance_pass=bool(abs(rc - 0.05) <= 0.02 + 1e-12),
                note="held-out size validation; independent true draws; stored B=2000/2000 calibration record applied; tolerance |rate-0.05|<=0.02"))
    return pd.DataFrame(rows)

def _betastr(vals):
    return "|".join(f"{float(x):g}" for x in sorted(float(v) for v in vals))


def _fixed_metrics(g, sigma):
    r = g[np.isclose(g["sigma"].to_numpy(float), float(sigma), atol=1e-9)]
    comp = r[r["calibrated_compatible"].astype(bool)].sort_values("beta")
    betas = comp["beta"].to_numpy(float)
    def has(x):
        return bool(np.any(np.isclose(betas, float(x), atol=1e-12)))
    return dict(
        n_compatible=int(len(comp)), compatible_betas=_betastr(betas),
        beta_min=float(betas.min()) if len(betas) else np.nan,
        beta_max=float(betas.max()) if len(betas) else np.nan,
        nonempty=bool(len(comp) > 0),
        beta0=has(0.0), small_positive=bool(any(has(x) for x in SP_BETAS)),
        beta1=has(1.0),
        max_p_omni=float(r["p_omni"].max()) if len(r) else np.nan,
        min_p_omni=float(r["p_omni"].min()) if len(r) else np.nan,
        original_n=int(r["original_compatible"].astype(bool).sum()))


def _free_metrics(g):
    comp = g[g["calibrated_compatible"].astype(bool)].sort_values(["beta", "sigma"])
    betas = comp["beta"].to_numpy(float); sigs = comp["sigma"].to_numpy(float)
    def has_b(x):
        return bool(np.any(np.isclose(betas, float(x), atol=1e-12)))
    return dict(
        n_compatible=int(len(comp)), compatible_betas=_betastr(np.unique(betas)),
        compatible_sigmas=_betastr(np.unique(sigs)),
        beta_min=float(betas.min()) if len(betas) else np.nan,
        beta_max=float(betas.max()) if len(betas) else np.nan,
        sigma_min=float(sigs.min()) if len(sigs) else np.nan,
        sigma_max=float(sigs.max()) if len(sigs) else np.nan,
        nonempty=bool(len(comp) > 0), beta0=has_b(0.0),
        small_positive=bool(any(has_b(x) for x in SP_BETAS)), beta1=has_b(1.0),
        max_p_omni=float(g["p_omni"].max()), min_p_omni=float(g["p_omni"].min()),
        original_n=int(g["original_compatible"].astype(bool).sum()))


def _key8(fixed, free):
    return (bool(fixed["nonempty"]), bool(fixed["beta0"]), bool(fixed["small_positive"]), bool(fixed["beta1"]),
            bool(free["nonempty"]), bool(free["beta0"]), bool(free["small_positive"]), bool(free["beta1"]))


def _key_changed_names(k_del, k_base):
    names = ["fixed_nonempty", "fixed_beta0", "fixed_sp", "fixed_beta1",
             "free_nonempty", "free_beta0", "free_sp", "free_beta1"]
    return [n for n, a, b in zip(names, k_del, k_base) if bool(a) != bool(b)]


def _digest_key_sig(k, fixed, free):
    # signature for attribution: fixed key booleans (if requested) + free booleans + free projections
    free_bools = ([free["nonempty"], free["beta0"], free["small_positive"], free["beta1"]]
                  if isinstance(free, dict) else [bool(x) for x in free])
    return json.dumps(dict(fixed=[bool(x) for x in fixed] if fixed is not None else None,
                           free=[bool(x) for x in free_bools],
                           free_betas=free["compatible_betas"], free_sigmas=free["compatible_sigmas"],
                           free_n=int(free["n_compatible"]),
                           free_beta_range=[None if not np.isfinite(free["beta_min"]) else float(free["beta_min"]),
                                            None if not np.isfinite(free["beta_max"]) else float(free["beta_max"])],
                           free_sigma_range=[None if not np.isfinite(free["sigma_min"]) else float(free["sigma_min"]),
                                             None if not np.isfinite(free["sigma_max"]) else float(free["sigma_max"])]),
                      sort_keys=True)


def _confirm_fixed_summary(fixed_grid, sigma, cf_rows):
    """Two-sided confirmation-adjusted fixed-reference summary at one sigma.

    Confirmed cells override primary compatibility in either direction. Regions with
    no confirmation draws at this sigma are explicitly unconfirmed (not qualified).
    """
    rs = fixed_grid[np.isclose(fixed_grid["sigma"].astype(float), float(sigma), atol=1e-9)].copy()
    prim = set(round(float(x), 12) for x in rs.loc[rs["calibrated_compatible"].astype(bool), "beta"])
    if cf_rows is not None and len(cf_rows):
        cf = cf_rows[np.isclose(cf_rows["sigma"].astype(float), float(sigma), atol=1e-9)].copy()
    else:
        cf = pd.DataFrame(columns=["beta", "sigma", "primary_compatible", "confirm_compatible", "confirmation_conflict"])
    conf = set(prim)
    n_c2i = 0; n_i2c = 0
    for _, cr in cf.iterrows():
        b = round(float(cr["beta"]), 12)
        is_conf = bool(cr["confirmation_conflict"])
        pc = bool(cr["primary_compatible"]); cc = bool(cr["confirm_compatible"])
        if is_conf:
            if pc and not cc:
                n_c2i += 1
            elif (not pc) and cc:
                n_i2c += 1
        if cc:
            conf.add(b)
        else:
            conf.discard(b)
    n_cells = int(len(cf)); n_conf = int(cf["confirmation_conflict"].sum()) if n_cells else 0
    if n_cells == 0:
        status = "unconfirmed_no_draws"
    elif n_conf > 0:
        status = "boundary_conflict"
    else:
        status = "confirmed_no_conflict"
    def has(x): return bool(any(abs(b - float(x)) <= 1e-12 for b in conf))
    return dict(primary_set=prim, confirmed_set=conf, n_cells=n_cells, n_conflicts=n_conf,
                n_c2i=n_c2i, n_i2c=n_i2c, status=status,
                qualified=bool(n_cells > 0 and n_conf == 0),
                confirmed_nonempty=bool(len(conf) > 0),
                confirmed_n_compatible=int(len(conf)),
                confirmed_compatible_betas=_betastr(sorted(conf)),
                confirmed_beta0=has(0.0), confirmed_small_positive=bool(any(has(x) for x in SP_BETAS)),
                confirmed_beta1=has(1.0))


def _confirm_free_summary(grid, cf_rows):
    """Two-sided confirmation-adjusted free-scatter cell count and conflict summary."""
    prim = set((round(float(r["beta"]), 12), round(float(r["sigma"]), 12))
               for _, r in grid[grid["calibrated_compatible"].astype(bool)].iterrows())
    if cf_rows is not None and len(cf_rows):
        cf = cf_rows.copy()
    else:
        cf = pd.DataFrame(columns=["beta", "sigma", "primary_compatible", "confirm_compatible", "confirmation_conflict"])
    conf = set(prim); n_c2i = 0; n_i2c = 0
    for _, cr in cf.iterrows():
        k = (round(float(cr["beta"]), 12), round(float(cr["sigma"]), 12))
        is_conf = bool(cr["confirmation_conflict"]); pc = bool(cr["primary_compatible"]); cc = bool(cr["confirm_compatible"])
        if is_conf:
            if pc and not cc: n_c2i += 1
            elif (not pc) and cc: n_i2c += 1
        if cc: conf.add(k)
        else: conf.discard(k)
    n_cells = int(len(cf)); n_conf = int(cf["confirmation_conflict"].sum()) if n_cells else 0
    if n_cells == 0: status = "unconfirmed_no_draws"
    elif n_conf > 0: status = "boundary_conflict"
    else: status = "confirmed_no_conflict"
    return dict(n_cells=n_cells, n_conflicts=n_conf, n_c2i=n_c2i, n_i2c=n_i2c,
                confirmed_n_cells=int(len(conf)), confirmed_nonempty=bool(len(conf) > 0),
                status=status, qualified=bool(n_cells > 0 and n_conf == 0))


def build_deletion_outputs(del_df, base_df, stage3_grid, conf_df):
    rows = []; stab = []
    for d in design_defs():
        did = d["design_id"]; mask = d["mask"]; th = d["threshold"]
        dg = del_df[del_df["design_id"] == did].copy()
        bg = base_df[(base_df["mask"] == mask) & (base_df["threshold"] == th)].copy()
        ag = stage3_grid[(stage3_grid["mask"] == mask) & (stage3_grid["threshold"] == th)].copy()
        di = dict(design_id=did, mask=mask, threshold=th, cohort_role=d["cohort_role"],
                  omitted_species=d["omitted_species"], n_remaining=int(d["n_remaining"]))
        dg_fixed = {}; bg_fixed = {}; dg_free = _free_metrics(dg); bg_free = _free_metrics(bg)
        for rn, rsig in (("pooled", SIGMA_POOL), ("legacy_only", SIGMA_LEG), ("current_only", SIGMA_CUR)):
            dm = _fixed_metrics(dg, rsig); bm = _fixed_metrics(bg, rsig)
            dg_fixed[rn] = dm; bg_fixed[rn] = bm
            for pfx, m in (("del", dm), ("base", bm)):
                for k, v in m.items():
                    di[f"{pfx}_fixed_{rn}_{k}"] = v
        # free columns
        for pfx, m in (("del", dg_free), ("base", bg_free)):
            for k, v in m.items():
                di[f"{pfx}_free_{k}"] = v
        di["del_fixed_pooled_key"] = "|".join(str(bool(x)) for x in _key8(dg_fixed["pooled"], dg_free))
        di["base_fixed_pooled_key"] = "|".join(str(bool(x)) for x in _key8(bg_fixed["pooled"], bg_free))
        kd = _key8(dg_fixed["pooled"], dg_free); kb = _key8(bg_fixed["pooled"], bg_free)
        changed = _key_changed_names(kd, kb)
        di["key_changed_primary"] = bool(len(changed) > 0); di["key_changed_count"] = int(len(changed))
        di["key_changed_names"] = "|".join(changed)
        # projection shift descriptive
        dproj = (dg_fixed["pooled"]["compatible_betas"], dg_free["n_compatible"], dg_free["compatible_betas"],
                 dg_free["beta_min"], dg_free["beta_max"], dg_free["sigma_min"], dg_free["sigma_max"])
        bproj = (bg_fixed["pooled"]["compatible_betas"], bg_free["n_compatible"], bg_free["compatible_betas"],
                 bg_free["beta_min"], bg_free["beta_max"], bg_free["sigma_min"], bg_free["sigma_max"])
        def _peq(a, b):
            if isinstance(a, float) and isinstance(b, float) and np.isnan(a) and np.isnan(b):
                return True
            return a == b
        di["projection_shift"] = bool(any(not _peq(a, b) for a, b in zip(dproj, bproj)))
        # audited Stage 3 baseline reference
        amid = ag[np.isclose(ag["sigma"], SIGMA_POOL, atol=1e-9)]
        am = _fixed_metrics(amid, SIGMA_POOL)
        a_free = _free_metrics(ag)
        for k, v in am.items():
            di[f"audited_fixed_pooled_{k}"] = v
        di["audited_vs_matched_key_equal"] = bool(_key8(am, a_free) == kb)
        # confirmation: propagate both deletion-side and matched-baseline comparison conflicts
        cf = conf_df[conf_df["dataset_key"] == did]
        base_key = f"baseline_matched|{mask}|{th}"
        cfb = conf_df[conf_df["dataset_key"] == base_key]
        di["n_deletion_confirmed_cells"] = int(len(cf)); di["n_deletion_confirmation_conflicts"] = int(cf["confirmation_conflict"].sum())
        di["n_baseline_confirmed_cells"] = int(len(cfb)); di["n_baseline_confirmation_conflicts"] = int(cfb["confirmation_conflict"].sum())
        di["n_confirmed_cells"] = int(len(cf)); di["n_confirmation_conflicts"] = int(cf["confirmation_conflict"].sum())
        di["deletion_confirmation_conflict"] = bool(len(cf) and cf["confirmation_conflict"].any())
        di["baseline_confirmation_conflict"] = bool(len(cfb) and cfb["confirmation_conflict"].any())
        di["comparison_confirmation_conflict"] = bool(di["deletion_confirmation_conflict"] or di["baseline_confirmation_conflict"])
        di["confirmation_conflict"] = bool(di["comparison_confirmation_conflict"])
        # Explicit qualification of free-scatter projection endpoints using all confirmed
        # non-reference-sigma cells (post-audit supplemental confirmation).
        cf_comp = pd.concat([cf, cfb], ignore_index=True) if len(cf) + len(cfb) else pd.DataFrame(columns=["sigma", "confirmation_conflict"])
        ref_sigs = (SIGMA_POOL, SIGMA_LEG, SIGMA_CUR)
        if len(cf):
            free_del = cf[~cf["sigma"].map(lambda x: any(abs(float(x) - rs) <= 1e-12 for rs in ref_sigs))]
        else:
            free_del = cf
        if len(cfb):
            free_base = cfb[~cfb["sigma"].map(lambda x: any(abs(float(x) - rs) <= 1e-12 for rs in ref_sigs))]
        else:
            free_base = cfb
        if len(cf_comp):
            is_ref = cf_comp["sigma"].map(lambda x: any(abs(float(x) - rs) <= 1e-12 for rs in ref_sigs))
            free_cf = cf_comp[~is_ref]
        else:
            free_cf = cf_comp
        di["n_deletion_free_scatter_confirmed_cells"] = int(len(free_del))
        di["n_deletion_free_scatter_confirmation_conflicts"] = int(free_del["confirmation_conflict"].sum()) if len(free_del) else 0
        di["deletion_free_scatter_boundary_conflict"] = bool(len(free_del) and free_del["confirmation_conflict"].any())
        di["n_baseline_free_scatter_confirmed_cells"] = int(len(free_base))
        di["n_baseline_free_scatter_confirmation_conflicts"] = int(free_base["confirmation_conflict"].sum()) if len(free_base) else 0
        di["baseline_free_scatter_boundary_conflict"] = bool(len(free_base) and free_base["confirmation_conflict"].any())
        di["n_free_scatter_confirmed_cells"] = int(len(free_cf))
        di["n_free_scatter_confirmation_conflicts"] = int(free_cf["confirmation_conflict"].sum()) if len(free_cf) else 0
        di["free_scatter_boundary_conflict"] = bool(len(free_cf) and free_cf["confirmation_conflict"].any())
        di["projection_status"] = ("boundary_conflict" if di["free_scatter_boundary_conflict"]
                                   else "no_boundary_conflict_in_confirmed_window")
        # Confirmation-adjusted fixed pooled region (two-sided overrides; unconfirmed cells keep primary)
        del_fcs = _confirm_fixed_summary(dg, SIGMA_POOL, cf)
        base_fcs = _confirm_fixed_summary(bg, SIGMA_POOL, cfb)
        di["del_confirmed_fixed_pooled_compatible_betas"] = del_fcs["confirmed_compatible_betas"]
        di["del_confirmed_fixed_pooled_n_compatible"] = int(del_fcs["confirmed_n_compatible"])
        di["del_confirmed_fixed_pooled_nonempty"] = bool(del_fcs["confirmed_nonempty"])
        di["base_confirmed_fixed_pooled_compatible_betas"] = base_fcs["confirmed_compatible_betas"]
        di["base_confirmed_fixed_pooled_n_compatible"] = int(base_fcs["confirmed_n_compatible"])
        di["base_confirmed_fixed_pooled_nonempty"] = bool(base_fcs["confirmed_nonempty"])
        di["confirmed_fixed_pooled_emptiness_changed"] = bool(del_fcs["confirmed_nonempty"] != base_fcs["confirmed_nonempty"])
        di["confirmed_fixed_pooled_compatible_set_changed"] = bool(del_fcs["confirmed_compatible_betas"] != base_fcs["confirmed_compatible_betas"])
        di["del_fixed_pooled_confirmation_status"] = del_fcs["status"]
        di["base_fixed_pooled_confirmation_status"] = base_fcs["status"]
        if di["confirmation_conflict"]:
            scls = "simulation_limited_or_unresolved"
        elif di["key_changed_primary"]:
            scls = "robust_change"
        else:
            scls = "no_key_change"
        di["stability_class"] = scls
        di["base_fixed_pooled_beta_set"] = bg_fixed["pooled"]["compatible_betas"]
        di["del_fixed_pooled_beta_set"] = dg_fixed["pooled"]["compatible_betas"]
        di["abs_free_count_change"] = float(abs(dg_free["n_compatible"] - bg_free["n_compatible"]))
        di["abs_fixed_beta_set_size_change"] = float(abs(len([x for x in dg_fixed["pooled"]["compatible_betas"].split("|") if x]) -
                                                             len([x for x in bg_fixed["pooled"]["compatible_betas"].split("|") if x])))
        rows.append(di)
        st = dict(design_id=did, mask=mask, threshold=th, cohort_role=d["cohort_role"],
                  omitted_species=d["omitted_species"], key_changed_primary=di["key_changed_primary"],
                  key_changed_count=di["key_changed_count"], key_changed_names=di["key_changed_names"],
                  projection_shift=di["projection_shift"], stability_class=scls,
                  confirmation_conflict=di["confirmation_conflict"],
                  deletion_confirmation_conflict=di["deletion_confirmation_conflict"],
                  baseline_confirmation_conflict=di["baseline_confirmation_conflict"],
                  comparison_confirmation_conflict=di["comparison_confirmation_conflict"],
                  n_confirmed_cells=di["n_confirmed_cells"],
                  n_confirmation_conflicts=di["n_confirmation_conflicts"],
                  n_baseline_confirmed_cells=di["n_baseline_confirmed_cells"],
                  n_baseline_confirmation_conflicts=di["n_baseline_confirmation_conflicts"],
                  n_free_scatter_confirmed_cells=di["n_free_scatter_confirmed_cells"],
                  n_free_scatter_confirmation_conflicts=di["n_free_scatter_confirmation_conflicts"],
                  n_deletion_free_scatter_confirmed_cells=di["n_deletion_free_scatter_confirmed_cells"],
                  n_deletion_free_scatter_confirmation_conflicts=di["n_deletion_free_scatter_confirmation_conflicts"],
                  n_baseline_free_scatter_confirmed_cells=di["n_baseline_free_scatter_confirmed_cells"],
                  n_baseline_free_scatter_confirmation_conflicts=di["n_baseline_free_scatter_confirmation_conflicts"],
                  deletion_free_scatter_boundary_conflict=di["deletion_free_scatter_boundary_conflict"],
                  baseline_free_scatter_boundary_conflict=di["baseline_free_scatter_boundary_conflict"],
                  free_scatter_boundary_conflict=di["free_scatter_boundary_conflict"],
                  projection_status=di["projection_status"],
                  del_confirmed_fixed_pooled_compatible_betas=di["del_confirmed_fixed_pooled_compatible_betas"],
                  del_confirmed_fixed_pooled_n_compatible=di["del_confirmed_fixed_pooled_n_compatible"],
                  del_confirmed_fixed_pooled_nonempty=di["del_confirmed_fixed_pooled_nonempty"],
                  base_confirmed_fixed_pooled_compatible_betas=di["base_confirmed_fixed_pooled_compatible_betas"],
                  base_confirmed_fixed_pooled_n_compatible=di["base_confirmed_fixed_pooled_n_compatible"],
                  base_confirmed_fixed_pooled_nonempty=di["base_confirmed_fixed_pooled_nonempty"],
                  confirmed_fixed_pooled_emptiness_changed=di["confirmed_fixed_pooled_emptiness_changed"],
                  confirmed_fixed_pooled_compatible_set_changed=di["confirmed_fixed_pooled_compatible_set_changed"],
                  del_fixed_pooled_confirmation_status=di["del_fixed_pooled_confirmation_status"],
                  base_fixed_pooled_confirmation_status=di["base_fixed_pooled_confirmation_status"],
                  del_fixed_pooled_key=di["del_fixed_pooled_key"], base_fixed_pooled_key=di["base_fixed_pooled_key"],
                  del_fixed_pooled_beta_set=dg_fixed["pooled"]["compatible_betas"],
                  base_fixed_pooled_beta_set=bg_fixed["pooled"]["compatible_betas"],
                  abs_free_count_change=di["abs_free_count_change"],
                  abs_fixed_beta_set_size_change=di["abs_fixed_beta_set_size_change"],
                  del_free_n_compatible=dg_free["n_compatible"], base_free_n_compatible=bg_free["n_compatible"],
                  note="Stability compares deletion to matched baseline (same mask/cohort/master innovations); region compatibility is not composite-model adequacy")
        stab.append(st)
    return pd.DataFrame(rows), pd.DataFrame(stab)


def build_reconciliation(del_df, base_df, stage3_grid, regs, conf_df):
    old = pd.read_csv(ROOT / "analysis/plateau_joint_calibration_stage3/stage3_influence_loo.tsv", sep="\t")
    rows = []
    for _, r in old.iterrows():
        did = f"{r['mask']}|{r['threshold']}|{r['omitted_species']}"
        beta = float(r["candidate_beta"])
        dsub = del_df[(del_df["design_id"] == did) & (del_df["beta"].round(12) == round(beta, 12)) &
                      (np.isclose(del_df["sigma"], SIGMA_POOL, atol=1e-9))]
        if len(dsub) != 1:
            raise RuntimeError(f"reconciliation missing deletion cell {did} beta={beta}")
        drow = dsub.iloc[0]
        bsub = base_df[(base_df["mask"] == r["mask"]) & (base_df["threshold"] == r["threshold"]) &
                       (base_df["beta"].round(12) == round(beta, 12)) & (np.isclose(base_df["sigma"], SIGMA_POOL, atol=1e-9))]
        if len(bsub) != 1:
            raise RuntimeError(f"reconciliation missing matched baseline {did} beta={beta}")
        brow = bsub.iloc[0]
        asub = stage3_grid[(stage3_grid["mask"] == r["mask"]) & (stage3_grid["threshold"] == r["threshold"]) &
                           (stage3_grid["beta"].round(12) == round(beta, 12)) & (np.isclose(stage3_grid["sigma"], SIGMA_POOL, atol=1e-9))]
        if len(asub) != 1:
            raise RuntimeError(f"reconciliation missing audited baseline {did} beta={beta}")
        arow = asub.iloc[0]
        regrow = regs[regs["design_id"] == did]
        if len(regrow) != 1:
            raise RuntimeError(f"reconciliation missing region row {did}")
        rg = regrow.iloc[0]
        old_flip = bool(r["compatibility_flip"])
        new_flip_m = bool(bool(drow["calibrated_compatible"]) != bool(brow["calibrated_compatible"]))
        new_flip_a = bool(bool(drow["calibrated_compatible"]) != bool(arow["calibrated_compatible"]))
        fixed_key_changed = bool(rg["key_changed_primary"])
        projection_changed = bool(rg["projection_shift"])
        region_changed = bool(fixed_key_changed or projection_changed)
        emptiness_changed = bool(bool(rg["del_fixed_pooled_nonempty"]) != bool(rg["base_fixed_pooled_nonempty"]))
        beta0_changed = bool(bool(rg["del_fixed_pooled_beta0"]) != bool(rg["base_fixed_pooled_beta0"]))
        sp_changed = bool(bool(rg["del_fixed_pooled_small_positive"]) != bool(rg["base_fixed_pooled_small_positive"]))
        beta1_changed = bool(bool(rg["del_fixed_pooled_beta1"]) != bool(rg["base_fixed_pooled_beta1"]))
        if old_flip and new_flip_m:
            rclass = "persisted_candidate_flip_with_region_change" if region_changed else "persisted_candidate_flip_no_region_change"
        elif old_flip and not new_flip_m:
            rclass = "old_candidate_flip_not_region_flip"
        elif (not old_flip) and new_flip_m:
            rclass = "new_candidate_flip_not_old"
        else:
            if fixed_key_changed:
                rclass = "no_candidate_flip_fixed_key_changed"
            elif projection_changed:
                rclass = "no_candidate_flip_projection_changed"
            else:
                rclass = "no_candidate_flip_no_region_change"
        base_key_rec = f"baseline_matched|{r['mask']}|{r['threshold']}"
        if len(conf_df):
            cfd_cand = conf_df[(conf_df["dataset_key"].astype(str) == did) & (conf_df["beta"].round(12) == round(beta, 12)) &
                               (np.isclose(conf_df["sigma"].astype(float), SIGMA_POOL, atol=1e-9))]
            cfb_cand = conf_df[(conf_df["dataset_key"].astype(str) == base_key_rec) & (conf_df["beta"].round(12) == round(beta, 12)) &
                               (np.isclose(conf_df["sigma"].astype(float), SIGMA_POOL, atol=1e-9))]
        else:
            cfd_cand = pd.DataFrame(); cfb_cand = pd.DataFrame()
        rows.append(dict(
            design_id=did, mask=r["mask"], threshold=r["threshold"], omitted_species=r["omitted_species"],
            candidate_beta=beta, candidate_sigma=float(SIGMA_POOL),
            old_p_omni=float(r["p_omni"]), old_compatible=bool(r["calibrated_compatible"]),
            old_flip=old_flip, old_delta_p_omni=float(r["delta_p_omni"]),
            new_deletion_p_omni=float(drow["p_omni"]), new_deletion_compatible=bool(drow["calibrated_compatible"]),
            new_matched_baseline_p_omni=float(brow["p_omni"]), new_matched_baseline_compatible=bool(brow["calibrated_compatible"]),
            new_audited_baseline_p_omni=float(arow["p_omni"]), new_audited_baseline_compatible=bool(arow["calibrated_compatible"]),
            new_flip_vs_matched_baseline=new_flip_m, new_flip_vs_audited_baseline=new_flip_a,
            delta_p_vs_matched_baseline=float(float(drow["p_omni"]) - float(brow["p_omni"])),
            delta_p_vs_audited_baseline=float(float(drow["p_omni"]) - float(arow["p_omni"])),
            region_key_changed=fixed_key_changed, region_key_changed_names=str(rg["key_changed_names"]),
            region_projection_changed=projection_changed,
            region_emptiness_changed_fixed_pooled=emptiness_changed,
            fixed_beta0_support_changed=beta0_changed, fixed_sp_support_changed=sp_changed,
            fixed_beta1_support_changed=beta1_changed,
            del_fixed_pooled_compatible_betas=str(rg["del_fixed_pooled_compatible_betas"]),
            base_fixed_pooled_compatible_betas=str(rg["base_fixed_pooled_compatible_betas"]),
            del_fixed_pooled_n_compatible=int(rg["del_fixed_pooled_n_compatible"]),
            base_fixed_pooled_n_compatible=int(rg["base_fixed_pooled_n_compatible"]),
            del_fixed_pooled_nonempty=bool(rg["del_fixed_pooled_nonempty"]),
            base_fixed_pooled_nonempty=bool(rg["base_fixed_pooled_nonempty"]),
            del_free_n_compatible=int(rg["del_free_n_compatible"]),
            base_free_n_compatible=int(rg["base_free_n_compatible"]),
            del_free_beta_min=float(rg["del_free_beta_min"]), del_free_beta_max=float(rg["del_free_beta_max"]),
            base_free_beta_min=float(rg["base_free_beta_min"]), base_free_beta_max=float(rg["base_free_beta_max"]),
            del_free_sigma_min=float(rg["del_free_sigma_min"]), del_free_sigma_max=float(rg["del_free_sigma_max"]),
            base_free_sigma_min=float(rg["base_free_sigma_min"]), base_free_sigma_max=float(rg["base_free_sigma_max"]),
            deletion_confirmation_conflict=bool(rg["deletion_confirmation_conflict"]),
            baseline_confirmation_conflict=bool(rg["baseline_confirmation_conflict"]),
            comparison_confirmation_conflict=bool(rg["comparison_confirmation_conflict"]),
            confirmed_fixed_pooled_emptiness_changed=bool(rg["confirmed_fixed_pooled_emptiness_changed"]),
            del_confirmed_fixed_pooled_compatible_betas=str(rg["del_confirmed_fixed_pooled_compatible_betas"]),
            base_confirmed_fixed_pooled_compatible_betas=str(rg["base_confirmed_fixed_pooled_compatible_betas"]),
            del_confirmed_fixed_pooled_nonempty=bool(rg["del_confirmed_fixed_pooled_nonempty"]),
            base_confirmed_fixed_pooled_nonempty=bool(rg["base_confirmed_fixed_pooled_nonempty"]),
            deletion_confirm_compatible=(bool(cfd_cand["confirm_compatible"].iloc[0]) if len(cfd_cand) == 1 else np.nan),
            matched_baseline_confirm_compatible=(bool(cfb_cand["confirm_compatible"].iloc[0]) if len(cfb_cand) == 1 else np.nan),
            candidate_flip_persists_on_confirmation=(bool(bool(cfd_cand["confirm_compatible"].iloc[0]) != bool(cfb_cand["confirm_compatible"].iloc[0])) if (len(cfd_cand) == 1 and len(cfb_cand) == 1) else np.nan),
            stability_class=str(rg["stability_class"]),
            reconciliation_class=rclass,
            note="Reconciles Stage 3 fixed-candidate LOO with Stage 4 matched-innovation full region rescan and explicit region/projection changes; candidate and region changes reported separately; differences reconciled, not hidden"))
    res = pd.DataFrame(rows)
    assert len(res) == 56 and int(res["old_flip"].sum()) == 13, (len(res), int(res["old_flip"].sum()))
    return res

def build_mask_reference_outputs(base_df, conf_df):
    summary_rows = []
    free_by_group = {}
    for (mask, th), g in base_df.groupby(["mask", "threshold"], sort=True):
        free_by_group[(mask, th)] = _free_metrics(g)
    for (mask, th), g in base_df.groupby(["mask", "threshold"], sort=True):
        fm = free_by_group[(mask, th)]
        bkey = f"baseline_matched|{mask}|{th}"
        bconf = conf_df[conf_df["dataset_key"] == bkey] if len(conf_df) else pd.DataFrame()
        free_cs = _confirm_free_summary(g, bconf)
        for sigma in sorted(g["sigma"].unique()):
            gm = _fixed_metrics(g, float(sigma))
            fcs = _confirm_fixed_summary(g, float(sigma), bconf)
            role = ("pooled" if abs(float(sigma) - SIGMA_POOL) <= 1e-12 else
                    ("legacy_only" if abs(float(sigma) - SIGMA_LEG) <= 1e-12 else
                     ("current_only" if abs(float(sigma) - SIGMA_CUR) <= 1e-12 else "other")))
            row = dict(mask=mask, threshold=th, sigma=float(sigma), sigma_role=role,
                       is_common_absolute=bool(any(abs(float(sigma) - x) <= 1e-12 for x in COMMON_ABS)))
            for k, v in gm.items():
                row[f"fixed_{k}"] = v
            for k, v in fm.items():
                row[f"free_{k}"] = v
            row["fixed_key"] = "|".join(str(bool(x)) for x in _key8(gm, fm))
            # Two-sided, draw-aware fixed region confirmation fields
            row["fixed_confirmed_compatible_betas"] = fcs["confirmed_compatible_betas"]
            row["fixed_confirmed_n_compatible"] = int(fcs["confirmed_n_compatible"])
            row["fixed_confirmed_nonempty"] = bool(fcs["confirmed_nonempty"])
            row["fixed_confirmed_beta0"] = bool(fcs["confirmed_beta0"])
            row["fixed_confirmed_small_positive"] = bool(fcs["confirmed_small_positive"])
            row["fixed_confirmed_beta1"] = bool(fcs["confirmed_beta1"])
            row["n_fixed_confirmation_cells"] = int(fcs["n_cells"])
            row["n_fixed_confirmation_conflicts"] = int(fcs["n_conflicts"])
            row["n_fixed_conflict_cells_compat_to_incompat"] = int(fcs["n_c2i"])
            row["n_fixed_conflict_cells_incompat_to_compat"] = int(fcs["n_i2c"])
            row["n_fixed_compatible_conflict_cells"] = int(fcs["n_c2i"])
            row["fixed_compatible_confirmation_conflict"] = bool(fcs["n_c2i"] > 0)
            row["fixed_incompatible_confirmation_conflict"] = bool(fcs["n_i2c"] > 0)
            row["fixed_any_confirmation_conflict"] = bool(fcs["n_conflicts"] > 0)
            row["fixed_region_confirmation_qualified"] = bool(fcs["qualified"])
            row["fixed_region_confirmation_status"] = str(fcs["status"])
            # Two-sided, draw-aware free-scatter confirmation fields
            row["free_scatter_confirmed_n_compatible"] = int(free_cs["confirmed_n_cells"])
            row["free_scatter_confirmed_nonempty"] = bool(free_cs["confirmed_nonempty"])
            row["n_free_scatter_confirmation_cells"] = int(free_cs["n_cells"])
            row["n_free_scatter_confirmation_conflicts"] = int(free_cs["n_conflicts"])
            row["n_free_scatter_conflict_cells_compat_to_incompat"] = int(free_cs["n_c2i"])
            row["n_free_scatter_conflict_cells_incompat_to_compat"] = int(free_cs["n_i2c"])
            row["n_free_scatter_compatible_conflict_cells"] = int(free_cs["n_c2i"])
            row["free_scatter_compatible_confirmation_conflict"] = bool(free_cs["n_c2i"] > 0)
            row["free_scatter_incompatible_confirmation_conflict"] = bool(free_cs["n_i2c"] > 0)
            row["free_scatter_any_confirmation_conflict"] = bool(free_cs["n_conflicts"] > 0)
            row["free_scatter_projection_confirmation_qualified"] = bool(free_cs["qualified"])
            row["free_scatter_region_confirmation_qualified"] = bool(free_cs["qualified"])
            row["free_scatter_projection_status"] = str(free_cs["status"])
            summary_rows.append(row)
    summ = pd.DataFrame(summary_rows)
    assert len(summ) == 4 * len(SIGMA_GRID)
    cal = summ[summ["sigma_role"].isin(["pooled", "legacy_only", "current_only"])].copy()
    assert len(cal) == 12
    common = summ[summ["is_common_absolute"]].copy()
    assert len(common) == 4 * len(COMMON_ABS)
    return summ, cal, common

def build_input_inventory(data):
    frames = data["frames"]
    rawL = pd.read_csv(ROOT / "results/vgp500/v1/swdef_audit/figure_data_species.tsv", sep="\t")
    rawC = pd.read_csv(ROOT / "results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv", sep="\t")
    win = pd.read_csv(ROOT / "analysis/plateau_effective_sampling/stage1_window_precision.tsv", sep="\t")
    obs_maps = {}
    for m in MASKS:
        s = win[win["mask"] == m]
        obs_maps[m] = {str(r["species"]): float(r["log10_var_total"]) if np.isfinite(float(r["log10_var_total"])) else np.nan
                       for _, r in s.iterrows()}
    full = list(FULL_SPECIES); nested = list(NESTED_SPECIES); lower = data["lower_species"]["legacy_primary"]
    masks = MASKS
    def series_from(fram, m, col):
        d = fram[m]
        return {str(r["species"]): r[col] for _, r in d.iterrows()}
    def compare_maps(a, b, species):
        av = []; bv = []; ncomp = 0; ndiff = 0; maxdiff = 0.0
        for sp in species:
            ha = sp in a and pd.notna(a[sp]); hb = sp in b and pd.notna(b[sp])
            if not (ha and hb):
                continue
            ncomp += 1
            va, vb = a[sp], b[sp]
            try:
                fa, fb = float(va), float(vb)
                if np.isfinite(fa) and np.isfinite(fb):
                    dd = abs(fa - fb)
                    maxdiff = max(maxdiff, dd)
                    if dd > 1e-12:
                        ndiff += 1
                else:
                    if str(va) != str(vb): ndiff += 1
            except Exception:
                if str(va) != str(vb): ndiff += 1
        return ncomp, ndiff, maxdiff
    def row_from(field, role, lsrc, csrc, used, subp, subo, mapsL, mapsC, species_groups, note, status_override=None):
        nf = len(species_groups["full"]); nn = len(species_groups["nested"]); nl = len(species_groups["lower"])
        cf, dfr, mf = compare_maps(mapsL, mapsC, species_groups["full"]) if mapsL is not None and mapsC is not None else (0, 0, 0.0)
        cn, dnr, mn = compare_maps(mapsL, mapsC, species_groups["nested"]) if mapsL is not None and mapsC is not None else (0, 0, 0.0)
        cl, dlr, ml = compare_maps(mapsL, mapsC, species_groups["lower"]) if mapsL is not None and mapsC is not None else (0, 0, 0.0)
        if status_override:
            status = status_override
        elif mapsL is None or mapsC is None:
            status = "not_available_in_both_sources"
        elif dfr + dnr + dlr == 0:
            status = "aligned"
        else:
            status = "differs"
        return dict(field=field, role=role, legacy_source=lsrc, current_source=csrc,
                    used_in_primary_model=bool(used), substitutable_primary=bool(subp),
                    substitutable_obsvar_sensitivity=bool(subo),
                    n_full_compared=int(cf), n_full_differing=int(dfr),
                    n_nested_compared=int(cn), n_nested_differing=int(dnr),
                    n_lower_compared=int(cl), n_lower_differing=int(dlr),
                    max_abs_diff_full=float(mf), max_abs_diff_nested=float(mn), max_abs_diff_lower=float(ml),
                    alignment_status=status, inseparable_note=note)
    rows = []
    # Derived primary inputs
    g = dict(full=full, nested=nested, lower=lower)
    HL = series_from(frames, "legacy_primary", "H"); HC = series_from(frames, "current_paf_matched", "H")
    rows.append(row_from("H", "primary_model_input", "frame pi_total (legacy_primary)", "frame pi_core/pi_total (current_paf_matched)",
                         True, True, False, HL, HC, g,
                         "Primary observed high-census diversity; difference combines current core-mask window selection and diversity estimate; substitutions are functional, not biological counterfactuals"))
    # lower_h derived per mask lower-reference H
    lhL = {str(sp): float(v) for sp, v in zip(lower, frames["legacy_primary"].loc[frames["legacy_primary"]["lower_reference"]].sort_values("species")["H"].to_numpy(float))}
    lhC = {str(sp): float(v) for sp, v in zip(lower, frames["current_paf_matched"].loc[frames["current_paf_matched"]["lower_reference"]].sort_values("species")["H"].to_numpy(float))}
    rows.append(row_from("lower_h", "primary_model_input_edge_reference", "lower_reference H legacy_primary", "lower_reference H current_paf_matched",
                         True, True, False, lhL, lhC, g,
                         "Only enters upper_edge_T reference; substituting it tests edge-reference input component only"))
    rows.append(row_from("obs_var", "sensitivity_model_input", "Stage 1 stage1_window_precision log10_var_total legacy", "Stage 1 stage1_window_precision log10_var_total current",
                         False, False, True, obs_maps["legacy_primary"], obs_maps["current_paf_matched"], g,
                         "Observation variance proxy is zero in primary Stage 3/4; substitution tested only in exploratory stage1_proxy sensitivity"))
    # Identical/explicit derived inputs
    for field, col, role, note in [
        ("nc", "nc", "aligned_model_input", "Census Nc identical between masks; not substitutable"),
        ("X", "X", "aligned_model_input", "log10 Nc identical; not substitutable"),
        ("clade", "clade", "aligned_model_input", "Clade identical; not substitutable"),
        ("log10_mu_clade", "log10_mu_clade", "aligned_model_input", "Bird/fish mutation calibration identical; not substitutable")]:
        rows.append(row_from(field, role, f"frame {col}", f"frame {col}", True, False, False,
                             series_from(frames, "legacy_primary", col), series_from(frames, "current_paf_matched", col), g, note))
    # Upstream covariates from raw schema
    upstream = ["n_win", "aligned", "mm", "f_core", "f_fringe", "f_junk", "pi_core", "pi_fringe", "pi_junk",
                "ts_core", "ts_fringe", "ts_junk", "ratio_core", "ratio_fringe", "pi_ch", "pi_co", "flag",
                "mass_g", "Ne_gc", "has_census", "has_mass"]
    Lmaps = {c: {str(r["species"]): r[c] for _, r in rawL.iterrows()} for c in rawL.columns if c not in ("species",)}
    Cmaps = {c: {str(r["species"]): r[c] for _, r in rawC.iterrows()} for c in rawC.columns if c not in ("species",)}
    for f in upstream:
        # prefer exact same field name; for H-like fields pi_core is raw H current, inventory only
        m1 = Lmaps.get(f); m2 = Cmaps.get(f)
        row = row_from(f, "upstream_mask_covariate_inventory_only", f"figure_data_species.{f}", f"current_core_mask_species_summary.{f}",
                       False, False, False, m1, m2, g,
                       "Upstream mask/window covariate not explicit Stage 3 model input; inventoried only; inseparable from H/window definition; no counterfactual substitution")
        rows.append(row)
    # Derived shared reference scalars
    for f, val, used, note in [
        ("sigma_ref_pooled", SIGMA_POOL, True, "Derived shared Stage 2 reference scatter calibration"),
        ("sigma_ref_legacy_only", SIGMA_LEG, True, "Derived legacy lower-reference scatter calibration; alternative mask reference calibration"),
        ("sigma_ref_current_only", SIGMA_CUR, True, "Derived current lower-reference scatter calibration; alternative mask reference calibration"),
        ("rho_mask", float(data["rho"]), True, "Derived shared paired-mask residual correlation from lower-reference species"),
        ("X0", float(data["X0"]), True, "Median log10 Nc of high-primary species; identical both masks")]:
        rows.append(dict(field=f, role="derived_reference_parameter", legacy_source="derived shared Stage 2", current_source="derived shared Stage 2",
                         used_in_primary_model=bool(used), substitutable_primary=False, substitutable_obsvar_sensitivity=False,
                         n_full_compared=0, n_full_differing=0, n_nested_compared=0, n_nested_differing=0,
                         n_lower_compared=0, n_lower_differing=0, max_abs_diff_full=0.0, max_abs_diff_nested=0.0,
                         max_abs_diff_lower=0.0, alignment_status="derived_shared", inseparable_note=note))
    res = pd.DataFrame(rows)
    return res


def _fixed_key_sig(subgrid, state, th, rsig):
    g = subgrid[(subgrid["state"] == state) & (subgrid["threshold"] == th)].copy()
    fx = _fixed_metrics(g, rsig)
    sig = json.dumps({"fixed_key_booleans": [bool(fx["nonempty"]), bool(fx["beta0"]),
                                              bool(fx["small_positive"]), bool(fx["beta1"])]}, sort_keys=True)
    return sig, fx


def _free_sig(subgrid, state, th):
    g = subgrid[(subgrid["state"] == state) & (subgrid["threshold"] == th)].copy()
    fm = _free_metrics(g)
    sig = _digest_key_sig(None, None, fm)
    return sig, fm


def _classify_state_sigs(sLL, sCC, sCL, sLC, conflict):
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


def build_substitution_outputs(sub_df, conf_df):
    summ = []
    for state in ("LL", "CL", "LC", "CC"):
        for th in ("Nc>=1e9", "Nc>=1e10"):
            g = sub_df[(sub_df["state"] == state) & (sub_df["threshold"] == th)]
            fm = _free_metrics(g)
            row = dict(state=state, H_source=state[0], lower_h_source=state[1], threshold=th,
                       n_remaining=int(len(FULL_SPECIES if th == "Nc>=1e9" else NESTED_SPECIES)))
            for rn, rsig in (("pooled", SIGMA_POOL), ("legacy_only", SIGMA_LEG), ("current_only", SIGMA_CUR)):
                m = _fixed_metrics(g, rsig)
                row[f"fixed_{rn}_nonempty"] = m["nonempty"]; row[f"fixed_{rn}_beta0"] = m["beta0"]
                row[f"fixed_{rn}_small_positive"] = m["small_positive"]; row[f"fixed_{rn}_beta1"] = m["beta1"]
                row[f"fixed_{rn}_n_compatible"] = m["n_compatible"]; row[f"fixed_{rn}_compatible_betas"] = m["compatible_betas"]
            for k, v in fm.items():
                row[f"free_{k}"] = v
            summ.append(row)
    sumdf = pd.DataFrame(summ)
    att_rows = []; path_rows = []
    ref_map = {"pooled": SIGMA_POOL, "legacy_only": SIGMA_LEG, "current_only": SIGMA_CUR}
    for th in ("Nc>=1e9", "Nc>=1e10"):
        # Free-scatter signatures and conflicts are evaluated separately from fixed reference.
        free_sigs = {}; free_mets = {}
        for st in ("LL", "CL", "LC", "CC"):
            free_sigs[st], free_mets[st] = _free_sig(sub_df, st, th)
        cf_sub = conf_df[(conf_df["dataset_key"].str.startswith("substitution|")) & (conf_df["threshold"] == th)] if len(conf_df) else pd.DataFrame()
        free_conflict = bool(len(cf_sub) and cf_sub["confirmation_conflict"].any())
        free_class, free_ord = _classify_state_sigs(free_sigs["LL"], free_sigs["CC"], free_sigs["CL"], free_sigs["LC"], free_conflict)
        # Fixed-reference rows: classification uses fixed key indicators only (four booleans),
        # never free-scatter projections, and conflicts only at that exact reference sigma.
        for rk, rsig in ref_map.items():
            fsigs = {}; fmx = {}
            for st in ("LL", "CL", "LC", "CC"):
                fsigs[st], fmx[st] = _fixed_key_sig(sub_df, st, th, rsig)
            if len(cf_sub):
                cfr = cf_sub[np.isclose(cf_sub["sigma"].astype(float), float(rsig), atol=1e-9)]
                fconf = bool(len(cfr) and cfr["confirmation_conflict"].any())
            else:
                fconf = False
            fclass, ford = _classify_state_sigs(fsigs["LL"], fsigs["CC"], fsigs["CL"], fsigs["LC"], fconf)
            att_rows.append(dict(
                cohort=th, reference_calibration=rk, attribution_scope="fixed_reference",
                signature_kind="fixed_key_indicators",
                signature_LL=fsigs["LL"], signature_CL=fsigs["CL"], signature_LC=fsigs["LC"], signature_CC=fsigs["CC"],
                fixed_signature_LL=fsigs["LL"], fixed_signature_CL=fsigs["CL"], fixed_signature_LC=fsigs["LC"], fixed_signature_CC=fsigs["CC"],
                free_signature_LL=free_sigs["LL"], free_signature_CL=free_sigs["CL"], free_signature_LC=free_sigs["LC"], free_signature_CC=free_sigs["CC"],
                LL_CC_differ=bool(fsigs["LL"] != fsigs["CC"]),
                H_localized=bool(fclass == "H_localized"), lower_reference_localized=bool(fclass == "lower_reference_localized"),
                interaction_or_order_dependent=bool(fclass == "interaction_or_order_dependent"),
                mixed_partial=bool(fclass == "mixed_partial_attribution"),
                order_dependent=ford, confirmation_conflict=fconf, attribution_class=fclass,
                fixed_attribution_class=fclass, fixed_order_dependent=ford, fixed_confirmation_conflict=fconf,
                fixed_LL_CC_differ=bool(fsigs["LL"] != fsigs["CC"]),
                free_scatter_attribution_class=free_class, free_scatter_order_dependent=free_ord,
                free_scatter_confirmation_conflict=free_conflict, free_LL_CC_differ=bool(free_sigs["LL"] != free_sigs["CC"]),
                free_scatter_projection_status=("boundary_conflict" if free_conflict else "no_boundary_conflict_in_confirmed_window"),
                note="Fixed-reference attribution uses fixed key indicators only; free-scatter projections and their attribution are reported separately; failure to localize is not evidence against mask differences"))
            for path in ("H_first_forward", "lower_first_forward", "H_first_reverse", "lower_first_reverse"):
                seq = {"H_first_forward": ["LL", "CL", "CC"], "lower_first_forward": ["LL", "LC", "CC"],
                       "H_first_reverse": ["CC", "LC", "LL"], "lower_first_reverse": ["CC", "CL", "LL"]}[path]
                path_rows.append(dict(cohort=th, attribution_scope="fixed_reference", reference_calibration=rk,
                                      signature_kind="fixed_key_indicators", path=path, state_sequence="->".join(seq),
                                      signature_LL=fsigs["LL"], signature_CL=fsigs["CL"], signature_LC=fsigs["LC"], signature_CC=fsigs["CC"],
                                      endpoint_equal=bool(fsigs["LL"] == fsigs["CC"]), order_dependent=ford,
                                      confirmation_conflict=fconf,
                                      note="Fixed-reference order-aware functional path; paired state evaluations; reversal covers both input orders"))
        att_rows.append(dict(
            cohort=th, reference_calibration="free_scatter", attribution_scope="free_scatter",
            signature_kind="free_scatter_key_and_projections",
            signature_LL=free_sigs["LL"], signature_CL=free_sigs["CL"], signature_LC=free_sigs["LC"], signature_CC=free_sigs["CC"],
            fixed_signature_LL="", fixed_signature_CL="", fixed_signature_LC="", fixed_signature_CC="",
            free_signature_LL=free_sigs["LL"], free_signature_CL=free_sigs["CL"], free_signature_LC=free_sigs["LC"], free_signature_CC=free_sigs["CC"],
            LL_CC_differ=bool(free_sigs["LL"] != free_sigs["CC"]),
            H_localized=bool(free_class == "H_localized"), lower_reference_localized=bool(free_class == "lower_reference_localized"),
            interaction_or_order_dependent=bool(free_class == "interaction_or_order_dependent"),
            mixed_partial=bool(free_class == "mixed_partial_attribution"),
            order_dependent=free_ord, confirmation_conflict=free_conflict, attribution_class=free_class,
            fixed_attribution_class="not_applicable", fixed_order_dependent=False, fixed_confirmation_conflict=False,
            fixed_LL_CC_differ=False,
            free_scatter_attribution_class=free_class, free_scatter_order_dependent=free_ord,
            free_scatter_confirmation_conflict=free_conflict, free_LL_CC_differ=bool(free_sigs["LL"] != free_sigs["CC"]),
            free_scatter_projection_status=("boundary_conflict" if free_conflict else "no_boundary_conflict_in_confirmed_window"),
            note="Free-scatter projection attribution is separate from fixed-reference key indicators; includes free key booleans and beta/sigma projections"))
        for path in ("H_first_forward", "lower_first_forward", "H_first_reverse", "lower_first_reverse"):
            seq = {"H_first_forward": ["LL", "CL", "CC"], "lower_first_forward": ["LL", "LC", "CC"],
                   "H_first_reverse": ["CC", "LC", "LL"], "lower_first_reverse": ["CC", "CL", "LL"]}[path]
            path_rows.append(dict(cohort=th, attribution_scope="free_scatter", reference_calibration="free_scatter",
                                  signature_kind="free_scatter_key_and_projections", path=path, state_sequence="->".join(seq),
                                  signature_LL=free_sigs["LL"], signature_CL=free_sigs["CL"], signature_LC=free_sigs["LC"], signature_CC=free_sigs["CC"],
                                  endpoint_equal=bool(free_sigs["LL"] == free_sigs["CC"]), order_dependent=free_ord,
                                  confirmation_conflict=free_conflict,
                                  note="Free-scatter order-aware functional path; paired state evaluations; reversal covers both input orders"))
    att = pd.DataFrame(att_rows); paths = pd.DataFrame(path_rows)
    assert len(sumdf) == 8 and len(att) == 8 and len(paths) == 32, (len(sumdf), len(att), len(paths))
    return sumdf, att, paths

def build_priority(stab):
    tier_map = []
    for _, r in stab.iterrows():
        scls = str(r["stability_class"])
        if scls == "robust_change": tier = 1
        elif scls == "simulation_limited_or_unresolved": tier = 2
        elif bool(r["projection_shift"]): tier = 3
        else: tier = 4
        tier_map.append(tier)
    st = stab.copy(); st["priority_tier"] = tier_map
    st = st.sort_values(["priority_tier", "key_changed_count", "abs_free_count_change",
                         "abs_fixed_beta_set_size_change", "design_id"],
                        ascending=[True, False, False, False, True]).reset_index(drop=True)
    st["priority_rank"] = np.arange(1, len(st) + 1)
    # per-species tally across all designs for same omitted species
    tally1 = st[st["priority_tier"] == 1].groupby("omitted_species").size().to_dict()
    tally2 = st[st["priority_tier"] == 2].groupby("omitted_species").size().to_dict()
    st["species_tier1_count"] = st["omitted_species"].map(lambda x: int(tally1.get(x, 0)))
    st["species_tier2_count"] = st["omitted_species"].map(lambda x: int(tally2.get(x, 0)))
    st["priority_note"] = "tier from stability_class/projection_shift; sorted by tier, changed-key count, free count change, fixed beta set size change, design_id; design influence not causal biology"
    return st


def build_obsvar_output(obs_df, sub_df):
    o = obs_df.copy(); s = sub_df.copy()
    o["_b"] = o["beta"].round(12); o["_s"] = o["sigma"].round(12); o["_t"] = o["threshold"]; o["_st"] = o["state"]
    s["_b"] = s["beta"].round(12); s["_s"] = s["sigma"].round(12); s["_t"] = s["threshold"]; s["_st"] = s["state"]
    z = s[["_st", "_t", "_b", "_s", "p_omni", "calibrated_compatible"]].rename(
        columns={"p_omni": "zero_obs_p_omni", "calibrated_compatible": "zero_obs_compatible"})
    m = o.merge(z, on=["_st", "_t", "_b", "_s"], how="left", validate="many_to_one")
    assert len(m) == len(o) and m["zero_obs_p_omni"].notna().all()
    m["delta_p_omni"] = m["p_omni"] - m["zero_obs_p_omni"]
    m["compatibility_flip_vs_zero"] = m["calibrated_compatible"] != m["zero_obs_compatible"]
    m = m.drop(columns=["_st", "_t", "_b", "_s"])
    return m


def build_diagnostics(baseline_repro_metrics, base_df, del_df, sub_df, obs_df, conf_df, val_df):
    rows = []
    def add(name, df, pcol="p_omni", mcse="p_omni_mcse"):
        rows.append(dict(family=name, n_rows=int(len(df)),
                         n_compatible=int(df["calibrated_compatible"].astype(bool).sum()) if "calibrated_compatible" in df else np.nan,
                         max_p_omni=float(df[pcol].max()) if len(df) else np.nan,
                         min_p_omni=float(df[pcol].min()) if len(df) else np.nan,
                         max_p_omni_mcse=float(df[mcse].max()) if mcse in df else np.nan,
                         n_confirmation_rows=np.nan, n_confirmation_conflicts=np.nan,
                         note="Stage 4 simulation diagnostics"))
    add("baseline_matched", base_df); add("deletion", del_df); add("substitution", sub_df); add("mask_obsvar_sensitivity", obs_df)
    rows.append(dict(family="baseline_reproduction", n_rows=int(len(baseline_repro_metrics)) if baseline_repro_metrics is not None else np.nan,
                     n_compatible=np.nan, max_p_omni=np.nan, min_p_omni=np.nan, max_p_omni_mcse=np.nan,
                     n_confirmation_rows=np.nan, n_confirmation_conflicts=np.nan,
                     note="See stage4_baseline_reproduction.tsv for metrics"))
    rows.append(dict(family="boundary_confirmation", n_rows=int(len(conf_df)), n_compatible=int(conf_df["confirm_compatible"].sum()) if len(conf_df) else 0,
                     max_p_omni=float(conf_df["confirm_p_omni"].max()) if len(conf_df) else np.nan,
                     min_p_omni=float(conf_df["confirm_p_omni"].min()) if len(conf_df) else np.nan,
                     max_p_omni_mcse=float(conf_df["confirm_mcse"].max()) if len(conf_df) else np.nan,
                     n_confirmation_rows=int(len(conf_df)),
                     n_confirmation_conflicts=int(conf_df["confirmation_conflict"].sum()) if len(conf_df) else 0,
                     note="Independent confirmation at fresh B_cal=B_test=4000"))
    rows.append(dict(family="calibration_validation", n_rows=int(len(val_df)),
                     n_compatible=int((val_df["rejection_rate_calibrated"] > 0.05).sum()) if len(val_df) else 0,
                     max_p_omni=np.nan, min_p_omni=np.nan, max_p_omni_mcse=float(val_df["mcse_calibrated"].max()) if len(val_df) else np.nan,
                     n_confirmation_rows=np.nan, n_confirmation_conflicts=np.nan,
                     note="Held-out size validation rows (B_val=2000; tolerance 0.05+/-0.02)"))
    return pd.DataFrame(rows)


def _compare_baseline(repro, stage3_grid):
    sg = stage3_grid.copy()
    r = repro.copy()
    r["k"] = r["mask"] + "|" + r["threshold"] + "|" + r["beta"].round(12).astype(str) + "|" + r["sigma"].round(12).astype(str)
    sg["k"] = sg["mask"] + "|" + sg["threshold"] + "|" + sg["beta"].round(12).astype(str) + "|" + sg["sigma"].round(12).astype(str)
    m = r.merge(sg, on="k", suffixes=("_new", "_old"), how="outer", indicator=True)
    n = len(m)
    matched = m[m["_merge"] == "both"]
    max_p = float(np.max(np.abs(matched["p_omni_new"].to_numpy(float) - matched["p_omni_old"].to_numpy(float)))) if len(matched) else np.inf
    flag_mism = int(np.sum(matched["calibrated_compatible_new"].astype(bool) != matched["calibrated_compatible_old"].astype(bool))) + \
                 int(np.sum(matched["original_compatible_new"].astype(bool) != matched["original_compatible_old"].astype(bool)))
    obsdiff = []
    for s in CORE:
        if f"obs_{s}_new" in matched.columns and f"obs_{s}_old" in matched.columns:
            obsdiff.append(float(np.max(np.abs(matched[f"obs_{s}_new"].to_numpy(float) - matched[f"obs_{s}_old"].to_numpy(float)))))
    max_obs = max(obsdiff) if obsdiff else np.inf
    miss = int(np.sum(m["_merge"] != "both"))
    rows = []
    rows.append(dict(check="primary_grid_p_omni", n_compared=int(len(matched)), max_abs_diff=max_p,
                     mismatch_count=miss + int(max_p > 1e-12), pass_=bool(len(matched) == 1824 and miss == 0 and max_p <= 1e-12),
                     note="Exact Stage 3 primary grid recomputation; p_omni absolute tolerance 1e-12"))
    rows.append(dict(check="primary_grid_flags", n_compared=int(len(matched)), max_abs_diff=np.nan,
                     mismatch_count=flag_mism + miss, pass_=bool(flag_mism == 0 and miss == 0),
                     note="calibrated_compatible and original_compatible exact mismatch count"))
    rows.append(dict(check="observed_core_statistics", n_compared=int(len(matched)), max_abs_diff=max_obs,
                     mismatch_count=int(max_obs > 1e-12), pass_=bool(max_obs <= 1e-12),
                     note="max absolute observed core-statistic difference across 1824 cells"))
    # compare fixed/free summaries to Stage3 committed tables
    fixed3 = pd.read_csv(ROOT / "analysis/plateau_joint_calibration_stage3/stage3_fixed_reference.tsv", sep="\t")
    free3 = pd.read_csv(ROOT / "analysis/plateau_joint_calibration_stage3/stage3_free_scatter_summary.tsv", sep="\t")
    fixed_new = []; free_new = []
    for (mask, th), g in r.groupby(["mask", "threshold"], sort=True):
        fm = _fixed_metrics(g, SIGMA_POOL); free = _free_metrics(g)
        fixed_new.append(dict(mask=mask, threshold=th, n_compatible=fm["n_compatible"], compatible_betas=fm["compatible_betas"],
                              beta0_compatible=fm["beta0"], beta1_compatible=fm["beta1"]))
        free_new.append(dict(mask=mask, threshold=th, n_compatible_pairs=free["n_compatible"],
                             compatible_betas=free["compatible_betas"], compatible_sigmas=free["compatible_sigmas"]))
    fnew = pd.DataFrame(fixed_new); frnew = pd.DataFrame(free_new)
    fsum_m = fixed3.merge(fnew, on=["mask", "threshold"], suffixes=("_old", "_new"), how="outer", indicator=True)
    def _normv(x):
        return "" if pd.isna(x) else str(x)
    f_mis = int(np.sum(fsum_m["_merge"] != "both")) + int(np.sum(fsum_m["n_compatible_old"].astype(float) != fsum_m["n_compatible_new"].astype(float))) + \
            int(np.sum(fsum_m["compatible_betas_old"].map(_normv) != fsum_m["compatible_betas_new"].map(_normv))) + \
            int(np.sum(fsum_m["beta0_compatible_old"].astype(bool) != fsum_m["beta0_compatible_new"].astype(bool))) + \
            int(np.sum(fsum_m["beta1_compatible_old"].astype(bool) != fsum_m["beta1_compatible_new"].astype(bool)))
    rows.append(dict(check="fixed_reference_summary", n_compared=int(len(fsum_m)), max_abs_diff=np.nan,
                     mismatch_count=f_mis, pass_=bool(f_mis == 0),
                     note="Compared to committed Stage 3 fixed_reference.tsv (4 mask/threshold groups)"))
    free_m = free3.merge(frnew, on=["mask", "threshold"], suffixes=("_old", "_new"), how="outer", indicator=True)
    ffree_mis = int(np.sum(free_m["_merge"] != "both")) + int(np.sum(free_m["n_compatible_pairs_old"].astype(int) != free_m["n_compatible_pairs_new"].astype(int))) + \
                int(np.sum(free_m["compatible_betas_old"].map(_normv) != free_m["compatible_betas_new"].map(_normv))) + \
                int(np.sum(free_m["compatible_sigmas_old"].map(_normv) != free_m["compatible_sigmas_new"].map(_normv)))
    rows.append(dict(check="free_scatter_summary", n_compared=int(len(free_m)), max_abs_diff=np.nan,
                     mismatch_count=ffree_mis, pass_=bool(ffree_mis == 0),
                     note="Compared to committed Stage 3 free_scatter_summary.tsv"))
    out = pd.DataFrame(rows).rename(columns={"pass_": "pass"})
    out.loc[len(out)] = {"check": "overall_baseline_reproduction", "n_compared": 1824,
                         "max_abs_diff": max_p, "mismatch_count": int(out["mismatch_count"].sum()),
                         "pass": bool(out["pass"].all()),
                         "note": "All baseline reproduction gates must pass before new primary outputs"}
    return out


def main():
    data = load_data()
    # Use process parallelism by sigma index; deterministic output sorted by keys.
    workers = int(os.environ.get("STAGE4_WORKERS", str(min(8, os.cpu_count() or 1))))
    results = []
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker) as ex:
        futs = [ex.submit(process_sigma, (si, float(sig))) for si, sig in enumerate(SIGMA_GRID)]
        for f in as_completed(futs):
            results.append(f.result())

    def coll(name):
        rows = [r for res in results for r in res[name]]
        return pd.DataFrame(rows)

    brepro = coll("baseline_repro").sort_values(["mask", "threshold", "beta", "sigma"]).reset_index(drop=True)
    bmatch = coll("baseline_matched").sort_values(["mask", "threshold", "beta", "sigma"]).reset_index(drop=True)
    del_df = coll("deletion").sort_values(["design_id", "sigma", "beta"]).reset_index(drop=True)
    sub_df = coll("substitution").sort_values(["state", "threshold", "sigma", "beta"]).reset_index(drop=True)
    obs_df = coll("obsvar").sort_values(["state", "threshold", "obs_var_source", "sigma", "beta"]).reset_index(drop=True)
    # Combine validation calibration records from all workers
    val_records = {}
    for res in results:
        val_records.update(res["val_records"])
    assert len(brepro) == 1824, len(brepro)
    assert len(bmatch) == 4 * len(BETA_GRID) * len(SIGMA_GRID), len(bmatch)
    assert len(del_df) == 28 * len(BETA_GRID) * len(SIGMA_GRID), len(del_df)
    assert len(sub_df) == 4 * 2 * len(BETA_GRID) * len(SIGMA_GRID), len(sub_df)
    assert len(obs_df) == 144, len(obs_df)
    # Baseline reproduction must pass before writing new primary outputs.
    stage3_grid = pd.read_csv(ROOT / "analysis/plateau_joint_calibration_stage3/stage3_omnibus_grid.tsv", sep="\t")
    brep = _compare_baseline(brepro, stage3_grid)
    if not bool(brep.loc[brep["check"] == "overall_baseline_reproduction", "pass"].iloc[0]):
        brep.to_csv(OUT / "stage4_baseline_reproduction.tsv", sep="\t", index=False)
        raise RuntimeError("Stage 3 baseline reproduction failed; stopping before new primary outputs")
    # Confirmation and held-out validation
    all_primary = pd.concat([bmatch, del_df, sub_df], ignore_index=True)
    conf = run_confirmation(data, all_primary)
    reg = dataset_registry()
    val = run_validation(data, val_records, reg)
    assert len(val) == 40 * 9, len(val)
    # Outputs
    brep.to_csv(OUT / "stage4_baseline_reproduction.tsv", sep="\t", index=False)
    bmatch.to_csv(OUT / "stage4_baseline_matched_grid.tsv", sep="\t", index=False)
    del_df.to_csv(OUT / "stage4_deletion_grid.tsv", sep="\t", index=False)
    sub_df.to_csv(OUT / "stage4_mask_substitution_grid.tsv", sep="\t", index=False)
    obs_out = build_obsvar_output(obs_df, sub_df)
    obs_out.to_csv(OUT / "stage4_mask_obsvar_sensitivity.tsv", sep="\t", index=False)
    conf.to_csv(OUT / "stage4_boundary_confirmation.tsv", sep="\t", index=False)
    csum = dict(n_confirmation_rows=int(len(conf)), n_conflicts=int(conf["confirmation_conflict"].sum()),
                n_key_beta_rows=int(conf["trigger_key_beta"].sum()), n_boundary_rows=int(conf["trigger_boundary"].sum()),
                n_key_beta_reference_rows=int(conf["trigger_key_beta_reference"].sum()),
                n_sigma_reference_rows=int(conf["trigger_sigma_reference"].sum()),
                conflicts_by_family=conf.groupby("family")["confirmation_conflict"].sum().astype(int).to_dict(),
                rows_by_family=conf.groupby("family").size().astype(int).to_dict(),
                conflicts_by_sigma_role=conf.groupby("sigma_role")["confirmation_conflict"].sum().astype(int).to_dict(),
                rows_by_sigma_role=conf.groupby("sigma_role").size().astype(int).to_dict(),
                B_cal=B_CONF, B_test=B_CONF_TEST, conflict_datasets=sorted(conf.loc[conf["confirmation_conflict"], "dataset_key"].astype(str).unique().tolist()),
                note="Independent fresh innovations at frozen B_cal=B_test=4000; all boundary-window cells across full sigma grid plus reference key-beta and prior LOO cells; sigma_role uses other for non-reference sigmas; two-sided conflicts propagated")
    (OUT / "stage4_boundary_confirmation_summary.json").write_text(json.dumps(csum, indent=2) + "\n")
    val.to_csv(OUT / "stage4_calibration_validation.tsv", sep="\t", index=False)
    # Region and attribution tables
    regs, stab = build_deletion_outputs(del_df, bmatch, stage3_grid, conf)
    regs.to_csv(OUT / "stage4_deletion_regions.tsv", sep="\t", index=False)
    stab.to_csv(OUT / "stage4_deletion_stability.tsv", sep="\t", index=False)
    rec = build_reconciliation(del_df, bmatch, stage3_grid, regs, conf)
    rec.to_csv(OUT / "stage4_deletion_reconciliation.tsv", sep="\t", index=False)
    summ, cal, common = build_mask_reference_outputs(bmatch, conf)
    summ.to_csv(OUT / "stage4_mask_reference_summary.tsv", sep="\t", index=False)
    cal.to_csv(OUT / "stage4_mask_reference_calibrations.tsv", sep="\t", index=False)
    common.to_csv(OUT / "stage4_mask_common_absolute.tsv", sep="\t", index=False)
    inv = build_input_inventory(data); inv.to_csv(OUT / "stage4_mask_input_inventory.tsv", sep="\t", index=False)
    ssum, att, paths = build_substitution_outputs(sub_df, conf)
    ssum.to_csv(OUT / "stage4_mask_substitution_summary.tsv", sep="\t", index=False)
    att.to_csv(OUT / "stage4_mask_attribution.tsv", sep="\t", index=False)
    paths.to_csv(OUT / "stage4_mask_attribution_paths.tsv", sep="\t", index=False)
    prio = build_priority(stab); prio.to_csv(OUT / "stage4_measurement_priority.tsv", sep="\t", index=False)
    diag = build_diagnostics(None, bmatch, del_df, sub_df, obs_out, conf, val)
    diag.to_csv(OUT / "stage4_simulation_diagnostics.tsv", sep="\t", index=False)
    val_pass_all = bool(val["size_tolerance_pass"].astype(bool).all())
    vj = dict(
        stage=4, run=D["run"], base_stage3_commit=D["base_stage3_commit"], design="stage4_design.json",
        status="computed", n_baseline_repro_rows=int(len(brepro)), baseline_reproduction_pass=bool(brep.loc[brep["check"] == "overall_baseline_reproduction", "pass"].iloc[0]),
        n_baseline_matched_rows=int(len(bmatch)), n_deletion_designs=int(regs["design_id"].nunique()),
        n_deletion_grid_rows=int(len(del_df)), n_deletion_regions=int(len(regs)), n_deletion_stability=int(len(stab)),
        n_reconciliation_rows=int(len(rec)), n_old_flips=int(rec["old_flip"].sum()),
        n_mask_inventory_rows=int(len(inv)), n_mask_reference_summary=int(len(summ)), n_mask_reference_calibrations=int(len(cal)),
        n_mask_common_absolute=int(len(common)), n_substitution_grid_rows=int(len(sub_df)), n_substitution_summary=int(len(ssum)),
        n_attribution_rows=int(len(att)), n_attribution_paths=int(len(paths)), n_obsvar_rows=int(len(obs_out)),
        n_confirmation_rows=int(len(conf)), n_confirmation_conflicts=int(conf["confirmation_conflict"].sum()),
        n_validation_rows=int(len(val)), size_tolerance_pass=val_pass_all,
        n_validation_pass=int(val["size_tolerance_pass"].astype(bool).sum()),
        n_validation_fail=int((~val["size_tolerance_pass"].astype(bool)).sum()),
        size_tolerance_abs=0.02,
        validation_failed_cells=val[~val["size_tolerance_pass"].astype(bool)][
            ["dataset_key", "family", "true_beta", "true_sigma", "rejection_rate_calibrated", "mcse_calibrated"]].to_dict("records"),
        n_priority_rows=int(len(prio)),
        n_old_flips_confirmed_persist=int(rec["candidate_flip_persists_on_confirmation"].fillna(False).astype(bool).sum()),
        n_primary_fixed_pooled_emptiness_changes=int((regs["del_fixed_pooled_nonempty"].astype(bool) != regs["base_fixed_pooled_nonempty"].astype(bool)).sum()),
        n_confirmed_fixed_pooled_emptiness_changes=int(regs["confirmed_fixed_pooled_emptiness_changed"].astype(bool).sum()),
        n_current_full_primary_region_gains=int(((regs["mask"] == "current_paf_matched") & (regs["threshold"] == "Nc>=1e9") &
                                                  regs["del_fixed_pooled_nonempty"].astype(bool) & (~regs["base_fixed_pooled_nonempty"].astype(bool))).sum()),
        n_current_full_gains_confirmed_empty=int(((regs["mask"] == "current_paf_matched") & (regs["threshold"] == "Nc>=1e9") &
                                                   regs["del_fixed_pooled_nonempty"].astype(bool) & (~regs["base_fixed_pooled_nonempty"].astype(bool)) &
                                                   (~regs["del_confirmed_fixed_pooled_nonempty"].astype(bool))).sum()),
        n_deletion_free_scatter_conflicts_min=int(regs["n_deletion_free_scatter_confirmation_conflicts"].min()),
        n_deletion_free_scatter_conflicts_max=int(regs["n_deletion_free_scatter_confirmation_conflicts"].max()),
        n_sigma_values=len(SIGMA_GRID), sigma_ref_pooled=float(SIGMA_POOL), rho_mask=float(data["rho"]), X0=float(data["X0"]),
        passes=dict(
            input_alignment=bool(len(FULL_SPECIES) == 9 and len(NESTED_SPECIES) == 5),
            baseline_reproduction=bool(brep.loc[brep["check"] == "overall_baseline_reproduction", "pass"].iloc[0]),
            baseline_matched_complete=bool(len(bmatch) == 1976),
            deletion_coverage=bool(len(regs) == 28 and set(regs["design_id"]) == set(d["design_id"] for d in design_defs())),
            deletion_grid_complete=bool(len(del_df) == 13832 and del_df["p_omni"].notna().all()),
            deletion_stability=bool(len(stab) == 28),
            reconciliation_complete=bool(len(rec) == 56 and int(rec["old_flip"].sum()) == 13),
            mask_inventory=bool(len(inv) > 0),
            mask_reference=bool(len(summ) == 104 and len(cal) == 12 and len(common) == 68),
            substitution_grid=bool(len(sub_df) == 3952 and sub_df["p_omni"].notna().all()),
            attribution_complete=bool(len(att) == 8 and len(paths) == 32),
            obsvar_sensitivity=bool(len(obs_out) == 144),
            boundary_confirmation=bool(len(conf) > 0 and conf["confirm_p_omni"].notna().all()),
            validation_coverage=bool(len(val) == 360 and val["rejection_rate_calibrated"].notna().all()),
            size_tolerance=val_pass_all,
            priority_complete=bool(len(prio) == 28),
            diagnostics=bool(len(diag) > 0)))
    (OUT / "stage4_validation.json").write_text(json.dumps(vj, indent=2) + "\n")
    print(json.dumps(vj, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
