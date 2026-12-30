#!/usr/bin/env python3
"""Stage 2: finite-population robustness map and focal-mixture feasibility."""
from __future__ import annotations
import os, sys, json, math, time, argparse, warnings
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
STAGE1 = os.path.join(REPO, "analysis", "biological_plateau_stage1")
OUT = HERE
sys.path.insert(0, HERE)
import model as sm

TARGET = 0.01643
BETA_CAP = 0.1
GC_RANGE = (0.386, 0.457)
NCS = ([10.0 ** (8.0 + 0.05 * i) for i in range(31)] +
       [10.0 ** (9.75 + 0.25 * i) for i in range(14)])
LOW_X = 9.5
LEVELS = (512, 1024, 2048, 4096, 8192)
E_COUPLING = 3.0e-6
E_COUPLING_SLOPE_DEX = 1.0e-6
E_INTERP_T = 2.0e-7
E_INTERP_BETA = 2.0e-5
E_INTERP_T_EXACT = 2.0e-5
E_INTERP_BETA_EXACT = 5.0e-5
SCALES = [0.0, 0.5, 1.0, 2.0, 10.0, 100.0, 1000.0]
PERM_G = (0.014, 0.05, 0.178)
SW_G = (0.05, 0.178)

_MODEL_CACHE = {}
def get_model(delta, mu, U):
    key = (float(delta), float(mu), float(U))
    if key not in _MODEL_CACHE:
        _MODEL_CACHE[key] = sm.GeneralModel(mu, U, delta)
    return _MODEL_CACHE[key]


def load_grid():
    df = pd.read_csv(os.path.join(STAGE1, "stage1_parameter_grid.tsv"), sep="\t")
    df = df[["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    assert len(df) == 90
    return df


def root_prepare_task(args):
    idx, delta, mu, U = args
    gm = get_model(delta, mu, U)
    p_c = float(gm.pstar)
    root_rows = []; missing_rows = []; scenarios = []
    for gv in PERM_G:
        Tinf = float(gm.static_total(gv))
        name = f"permanent_g{gv:g}".replace("0.014", "0.014")
        scenarios.append(dict(name=name, kind="permanent", g=float(gv),
                              factor=0.0, lambda_rate=0.0,
                              T_large_census=Tinf,
                              lambda_unc_rel=0.0, dT_dlambda_log=0.0,
                              root_quad_err=0.0))
    for gv in SW_G:
        Tstatic = float(gm.static_total(gv))
        if not (Tstatic < TARGET):
            root_rows.append(dict(combo_idx=idx, delta=delta, mu=mu, U=U,
                                  pstar=p_c, g=gv, static_total_g=Tstatic,
                                  root_exists=False, n128=np.nan, n256=np.nan,
                                  n512=np.nan, n2048=np.nan, central=np.nan,
                                  halfrange=np.nan, rel_halfrange=np.nan,
                                  missing_reason="static_total_ge_target"))
            missing_rows.append(dict(combo_idx=idx, delta=delta, mu=mu, U=U,
                                     pstar=p_c, g=gv, static_total_g=Tstatic,
                                     target=TARGET,
                                     missing_reason="static_total_ge_target"))
            continue
        rr = gm.lambda_roots(gv, nlist=(128, 256, 512, 2048))
        if not np.isfinite(rr.get("central", np.nan)):
            root_rows.append(dict(combo_idx=idx, delta=delta, mu=mu, U=U,
                                  pstar=p_c, g=gv, static_total_g=Tstatic,
                                  root_exists=False, n128=rr.get("n128", np.nan),
                                  n256=rr.get("n256", np.nan), n512=rr.get("n512", np.nan),
                                  n2048=rr.get("n2048", np.nan), central=np.nan,
                                  halfrange=np.nan, rel_halfrange=np.nan,
                                  missing_reason="root_bracket_failed"))
            missing_rows.append(dict(combo_idx=idx, delta=delta, mu=mu, U=U,
                                     pstar=p_c, g=gv, static_total_g=Tstatic,
                                     target=TARGET, missing_reason="root_bracket_failed"))
            continue
        root_rows.append(dict(combo_idx=idx, delta=delta, mu=mu, U=U,
                              pstar=p_c, g=gv, static_total_g=Tstatic,
                              root_exists=True, n128=rr["n128"], n256=rr["n256"],
                              n512=rr["n512"], n2048=rr["n2048"],
                              central=rr["central"], halfrange=rr["halfrange"],
                              rel_halfrange=rr["rel_halfrange"],
                              missing_reason=""))
        for fac, tag in ((0.5, "half"), (1.0, "full")):
            lam = float(fac * rr["central"])
            Tinf512 = float(gm.large_census(gv, lam, n=512))
            Tinf1024 = float(gm.large_census(gv, lam, n=1024))
            # Conservative quadrature allowance: eight times the last Gauss-
            # Legendre refinement change plus a 1e-10 floor.  Independent
            # recurrence and order-4096 checks show the n=512 limit residual is
            # bounded well inside this allowance for every full-root case.
            root_quad_err = 8.0 * abs(Tinf1024 - Tinf512) + 1.0e-10
            Tinf = Tinf512
            dT = float((gm.large_census(gv, lam * math.exp(1e-3), n=256) -
                        gm.large_census(gv, lam * math.exp(-1e-3), n=256)) / (2.0 * 1e-3))
            scenarios.append(dict(name=f"sw_g{gv:g}_{tag}", kind="switching",
                                  g=float(gv), factor=float(fac), lambda_rate=lam,
                                  T_large_census=Tinf,
                                  lambda_unc_rel=float(rr["rel_halfrange"]),
                                  dT_dlambda_log=dT,
                                  root_quad_err=float(root_quad_err)))
    combo = dict(combo_idx=idx, delta=float(delta), mu=float(mu), U=float(U),
                 pstar=p_c, scenarios=scenarios)
    return combo, root_rows, missing_rows


def _T_fast(gm, Nc, g, kind, lam):
    Nc = float(Nc)
    pm = gm.p_moments(Nc)
    pq = gm.p_quadrature(Nc, n_low=4, n_high=4)
    QS = 0.0
    if kind == "permanent":
        for pp, ww in zip(pq["p"], pq["w"]):
            QS += ww * pp * pp * float(gm.q_s_exact_1d(0.2 * Nc, g * pp * pp))
    elif kind == "switching":
        for pp, ww in zip(pq["p"], pq["w"]):
            QS += ww * pp * pp * float(gm.reduced_p1_switching_Q_fixed(
                Nc, g * pp * pp, lam * pp))
    elif kind == "ws_only":
        return float(pm["H"] + pm["qid"] * (1.0 - pm["H"]))
    return float(pm["H"] + pm["QW"] + QS)


def _beta_fast(gm, Nc, g, kind, lam):
    Nc = float(Nc); h1 = 1.0e-3; h2 = 5.0e-4
    T0 = _T_fast(gm, Nc, g, kind, lam)
    def b(h):
        Tp = _T_fast(gm, Nc * math.exp(h), g, kind, lam)
        Tm = _T_fast(gm, Nc * math.exp(-h), g, kind, lam)
        return ((Tp - Tm) / (2.0 * h)) / T0
    b1 = b(h1); b2 = b(h2)
    return float(b1), float(abs(b1 - b2) + 1.0e-12)


def scenario_task(args):
    combo, scen = args
    delta = combo["delta"]; mu = combo["mu"]; U = combo["U"]
    gm = get_model(delta, mu, U)
    idx = combo["combo_idx"]; name = scen["name"]; kind = scen["kind"]
    g = float(scen["g"]); lam = float(scen["lambda_rate"])
    root_rel = float(scen["lambda_unc_rel"])
    root_quad_err = float(scen.get("root_quad_err", 0.0))
    root_err = abs(float(scen["dT_dlambda_log"])) * root_rel + root_quad_err
    rows = []
    for Nc in NCS:
        x = math.log10(Nc)
        pm = gm.p_moments(Nc)
        pq = gm.p_quadrature(Nc, n_low=4, n_high=4)
        H = pm["H"]; QW = pm["QW"]
        trunc = 0.0; qmin = 0.0; qexp = 1.0 if kind == "permanent" else 0.0
        if kind == "permanent":
            QS = 0.0
            for pp, ww in zip(pq["p"], pq["w"]):
                QS += ww * pp * pp * float(gm.q_s_exact_1d(0.2 * Nc, g * pp * pp))
            T = H + QW + QS
        elif kind == "ws_only":
            T = H + pm["qid"] * (1.0 - H)
            QS = T - H - QW
        elif kind == "switching" and x <= LOW_X + 1e-12:
            QS = 0.0
            for pp, ww in zip(pq["p"], pq["w"]):
                QS += ww * pp * pp * float(gm.reduced_p1_switching_Q_fixed(
                    Nc, g * pp * pp, lam * pp))
            T = H + QW + QS
        else:
            QS = 0.0; trunc_sum = 0.0; qmin_min = 0.0; qexp_max = 0.0
            for pp, ww in zip(pq["p"], pq["w"]):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    r = gm.fixed_p_Q_high(Nc, g * pp * pp, lam * pp,
                                          Nseg=16384, error_floor=1.0e-6)
                QS += ww * pp * pp * r["Q"]
                trunc_sum += ww * pp * pp * r["trunc"]
                qmin_min = min(qmin_min, r["qmin"])
                qexp_max = max(qexp_max, r["qexp"])
            T = H + QW + QS
            trunc = float(trunc_sum); qmin = float(qmin_min); qexp = float(qexp_max)
        pquad_err = max(1.0e-9, 0.01 * pm["H_quad_err"] + pm["QW_quad_err"])
        interp_T = E_INTERP_T_EXACT if kind in ("permanent", "ws_only") else E_INTERP_T
        coupling_err = 0.0 if kind == "ws_only" else E_COUPLING
        T_err_base = trunc + pquad_err + root_err + interp_T
        T_err = T_err_base + coupling_err
        row = dict(combo_idx=idx, delta=delta, mu=mu, U=U,
                   scenario=name, kind=kind, g=g,
                   factor=scen.get("factor", 0.0), lambda_rate=lam,
                   lambda_unc_rel=root_rel, log10Nc=x, Nc=Nc,
                   T=float(T), H=float(H), QW=float(QW), QS=float(QS),
                   T_large_census=float(scen["T_large_census"]),
                   root_quad_err=float(root_quad_err),
                   T_minus_limit=float(T - scen["T_large_census"]),
                   trunc_err=float(trunc), pquad_err=float(pquad_err),
                   root_err=float(root_err), coupling_err=float(coupling_err),
                   interp_T=float(interp_T), T_err_base=float(T_err_base),
                   T_err=float(T_err), qmin=float(qmin), qexp=float(qexp),
                   p_mean=float(pm["p_mean"]), p_nodes=int(len(pq["p"])))
        if kind in ("permanent", "ws_only") or (kind == "switching" and x <= LOW_X + 1e-12):
            bex, bstep = _beta_fast(gm, Nc, g, kind, lam)
            row["beta_exact_flag"] = True
            row["beta_exact"] = bex
            row["beta_step_err"] = bstep
        else:
            row["beta_exact_flag"] = False
            row["beta_exact"] = np.nan
            row["beta_step_err"] = 0.0
        rows.append(row)
    return rows


def _dense_status_coherent(Td, bd, errT_base_d, errB_base_d, scale,
                          coupling=sm.E_COUPLING,
                          coupling_slope_dex=sm.E_COUPLING_SLOPE_DEX):
    cb = sm.coherent_bounds(Td, bd, errT_base_d, errB_base_d, scale,
                            coupling=coupling, coupling_slope_dex=coupling_slope_dex)
    Tlo = cb["Tlo"]; Thi = cb["Thi"]
    Blo = cb["beta_lo"]; Bhi = cb["beta_hi"]
    sup = (Thi <= TARGET) & (Blo >= -BETA_CAP) & (Bhi <= BETA_CAP)
    exc = (Tlo > TARGET) | (Blo > BETA_CAP) | (Bhi < -BETA_CAP)
    if np.all(sup): status = "supported"
    elif np.any(exc): status = "excluded"
    else: status = "unresolved"
    old_sup = (Thi <= TARGET) & (Blo >= 0.0) & (Bhi <= BETA_CAP)
    old_exc = (Tlo > TARGET) | (Blo > BETA_CAP) | (Bhi < 0.0)
    if np.all(old_sup): old_status = "supported"
    elif np.any(old_exc): old_status = "excluded"
    else: old_status = "unresolved"
    def spans(mask):
        out = []
        if not np.any(mask): return out
        idx = np.where(mask)[0]; st = prev = int(idx[0])
        for k in idx[1:]:
            k = int(k)
            if k == prev + 1: prev = k
            else:
                out.append([float(8.0 + 5.0 * st / 4000.0), float(8.0 + 5.0 * prev / 4000.0)])
                st = prev = k
        out.append([float(8.0 + 5.0 * st / 4000.0), float(8.0 + 5.0 * prev / 4000.0)])
        return out
    return dict(status=status, old_status=old_status,
                supported_spans=spans(sup), excluded_spans=spans(exc),
                Tlo=Tlo, Thi=Thi, Blo=Blo, Bhi=Bhi, cb=cb,
                supported=bool(np.all(sup)))


def summarize_case(d):
    d = d.sort_values("log10Nc").reset_index(drop=True)
    x = d.log10Nc.to_numpy(float); logN = x * math.log(10.0)
    T = d["T"].to_numpy(float); logT = np.log(T)
    splT = CubicSpline(logN, T, bc_type="not-a-knot")
    beta_spline = splT(logN, 1) / T
    beta_loc = []
    for i in range(len(x)):
        win = min(5, len(x))
        start = max(0, min(len(x) - win, i - win // 2))
        idx = np.arange(start, start + win)
        xc = x[idx] - x[i]
        coef = np.polyfit(xc, T[idx], min(4, win - 1))
        beta_loc.append(float(coef[-2] / math.log(10.0) / T[i]))
    beta_loc = np.asarray(beta_loc)
    beta = beta_spline.copy(); interp_beta = np.zeros(len(x))
    exact_flag = d.beta_exact_flag.to_numpy(bool)
    beta_step = d.beta_step_err.to_numpy(float)
    for i in range(len(x)):
        if exact_flag[i]:
            beta[i] = float(d.beta_exact.iloc[i]); interp_beta[i] = 0.0
        else:
            interp_beta[i] = abs(beta[i] - beta_loc[i])
    trunc = d.trunc_err.to_numpy(float)
    pquad = d.pquad_err.to_numpy(float)
    root = d.root_err.to_numpy(float)
    coupling = d.coupling_err.to_numpy(float)
    interp_T = d.interp_T.to_numpy(float)
    T_err_base = trunc + pquad + root + interp_T
    T_err = T_err_base + coupling
    kind = str(d.kind.iloc[0])
    interp_b = E_INTERP_BETA_EXACT if kind in ("permanent", "ws_only") else E_INTERP_BETA
    def beta_err_at(scale):
        err_env = T_err_base + scale * coupling
        be = []
        for i in range(len(x)):
            slopes = []
            if i > 0:
                slopes.append(abs((err_env[i] - err_env[i - 1]) /
                                  (logN[i] - logN[i - 1])))
            if i + 1 < len(x):
                slopes.append(abs((err_env[i + 1] - err_env[i]) /
                                  (logN[i + 1] - logN[i])))
            e_trunc_d = max(slopes) if slopes else 0.0
            e_coupling_d = scale * E_COUPLING_SLOPE_DEX / math.log(10.0)
            e_root_d = root[i] / max(T[i], 1e-12)
            be.append(float((e_trunc_d + e_coupling_d + e_root_d) / max(T[i], 1e-12)
                            + interp_beta[i] + beta_step[i] + interp_b))
        return np.asarray(be)
    be_base = beta_err_at(0.0)
    xd = np.linspace(8.0, 13.0, 4001)
    logNd = xd * math.log(10.0)
    Td = splT(logNd); bsp = CubicSpline(logN, beta, bc_type="not-a-knot")
    betad = bsp(logNd)
    errT_base_d = np.interp(xd, x, T_err_base)
    errT_coup_d = np.interp(xd, x, coupling)
    errB_base_d = np.interp(xd, x, be_base)
    coup_const = float(coupling[0])
    slope_const = E_COUPLING_SLOPE_DEX if coup_const > 0.0 else 0.0
    res = {}
    for sc in SCALES:
        c = _dense_status_coherent(Td, betad, errT_base_d, errB_base_d, sc,
                                   coupling=coup_const, coupling_slope_dex=slope_const)
        res[sc] = c
    base = res[1.0]
    # coherent support-loss critical scale for supported baseline cases
    crit_scale = None; crit_kind = None
    if base["status"] == "supported":
        def supported_at(sc):
            cb = sm.coherent_bounds(Td, betad, errT_base_d, errB_base_d, sc,
                                    coupling=coup_const, coupling_slope_dex=slope_const)
            sup = (cb["Thi"] <= TARGET) & (cb["beta_lo"] >= -BETA_CAP) & (cb["beta_hi"] <= BETA_CAP)
            return bool(np.all(sup))
        if supported_at(0.0):
            hi = 1.0
            for _ in range(60):
                if not supported_at(hi):
                    break
                hi *= 2.0
            if supported_at(hi):
                crit_scale = float("inf"); crit_kind = "not_lost"
            else:
                lo = 0.0
                for _ in range(48):
                    mid = 0.5 * (lo + hi)
                    if supported_at(mid): lo = mid
                    else: hi = mid
                crit_scale = float(0.5 * (lo + hi))
                # identify binding condition at slightly above boundary
                cb = sm.coherent_bounds(Td, betad, errT_base_d, errB_base_d, hi,
                                        coupling=coup_const, coupling_slope_dex=slope_const)
                if np.any(cb["Thi"] > TARGET): crit_kind = "T_upper"
                elif np.any(cb["beta_lo"] < -BETA_CAP): crit_kind = "beta_lower"
                elif np.any(cb["beta_hi"] > BETA_CAP): crit_kind = "beta_upper"
                else: crit_kind = "other"
        else:
            crit_scale = float("nan"); crit_kind = "not_supported_at_0"
    # coherent envelopes on the 45-point stationary grid at baseline scale 1
    cb_grid = sm.coherent_bounds(T, beta, T_err_base, be_base, 1.0,
                                 coupling=coup_const, coupling_slope_dex=slope_const)
    ep_lo = res[1.0]["Tlo"][0]; ep_hi = res[1.0]["Thi"][0]
    blo0 = res[1.0]["Blo"][0]; bhi0 = res[1.0]["Bhi"][0]
    ep_lo_hi = res[1.0]["Tlo"][-1]; ep_hi_hi = res[1.0]["Thi"][-1]
    blo1 = res[1.0]["Blo"][-1]; bhi1 = res[1.0]["Bhi"][-1]
    def ep_status(tlo, thi, blo, bhi):
        if thi <= TARGET and blo >= -BETA_CAP and bhi <= BETA_CAP: return "supported"
        if tlo > TARGET or blo > BETA_CAP or bhi < -BETA_CAP: return "excluded"
        return "unresolved"
    sign_status = []
    for i in range(len(x)):
        c = T[i] - d.T_large_census.iloc[i]
        if c + T_err[i] < 0: sign_status.append("below_controlled")
        elif c - T_err[i] > 0: sign_status.append("above_controlled")
        else: sign_status.append("unresolved")
    sign_status = np.asarray(sign_status)
    def sign_spans(tag):
        out = []
        idx = np.where(sign_status == tag)[0]
        if len(idx):
            st = prev = int(idx[0])
            for k in idx[1:]:
                k = int(k)
                if k == prev + 1: prev = k
                else:
                    out.append([float(x[st]), float(x[prev])]); st = prev = k
            out.append([float(x[st]), float(x[prev])])
        return out
    d = d.copy()
    d["beta"] = beta; d["beta_spline"] = beta_spline; d["beta_local"] = beta_loc
    d["interp_beta_err"] = interp_beta; d["beta_step_err"] = beta_step
    d["beta_err_base"] = be_base
    d["beta_lo"] = cb_grid["beta_lo"]; d["beta_hi"] = cb_grid["beta_hi"]
    with np.errstate(invalid="ignore"):
        d["beta_err"] = np.maximum(beta - cb_grid["beta_lo"], cb_grid["beta_hi"] - beta)
    d["T_lo"] = T - T_err; d["T_hi"] = T + T_err
    d["T_err"] = T_err; d["coupling_err"] = coupling
    d["correction_sign_status"] = sign_status
    summary = dict(
        combo_idx=int(d.combo_idx.iloc[0]), delta=float(d.delta.iloc[0]),
        mu=float(d.mu.iloc[0]), U=float(d.U.iloc[0]), scenario=str(d.scenario.iloc[0]),
        kind=str(d.kind.iloc[0]), g=float(d.g.iloc[0]),
        factor=float(d.factor.iloc[0]), lambda_rate=float(d.lambda_rate.iloc[0]),
        lambda_unc_rel=float(d.lambda_unc_rel.iloc[0]),
        T_large_census=float(d.T_large_census.iloc[0]),
        T_min_lo=float(res[1.0]["Tlo"].min()), T_max_hi=float(res[1.0]["Thi"].max()),
        beta_min_lo=float(res[1.0]["Blo"].min()), beta_max_hi=float(res[1.0]["Bhi"].max()),
        nominal_T_min=float(Td.min()), nominal_T_max=float(Td.max()),
        nominal_beta_min=float(betad.min()), nominal_beta_max=float(betad.max()),
        primary_status=base["status"], old_one_sided_status=base["old_status"],
        supported_spans_json=json.dumps(base["supported_spans"]),
        excluded_spans_json=json.dumps(base["excluded_spans"]),
        endpoint_low_status=ep_status(ep_lo, ep_hi, blo0, bhi0),
        endpoint_high_status=ep_status(ep_lo_hi, ep_hi_hi, blo1, bhi1),
        endpoint_low_T_lo=float(ep_lo), endpoint_low_T_hi=float(ep_hi),
        endpoint_high_T_lo=float(ep_lo_hi), endpoint_high_T_hi=float(ep_hi_hi),
        endpoint_low_beta_lo=float(blo0), endpoint_low_beta_hi=float(bhi0),
        endpoint_high_beta_lo=float(blo1), endpoint_high_beta_hi=float(bhi1),
        correction_below_controlled_n=int((sign_status == "below_controlled").sum()),
        correction_above_controlled_n=int((sign_status == "above_controlled").sum()),
        correction_unresolved_n=int((sign_status == "unresolved").sum()),
        correction_below_spans_json=json.dumps(sign_spans("below_controlled")),
        correction_above_spans_json=json.dumps(sign_spans("above_controlled")),
        correction_unresolved_spans_json=json.dumps(sign_spans("unresolved")),
        trunc_max=float(trunc.max()), pquad_max=float(pquad.max()),
        root_max=float(root.max()), coupling=float(coupling[0]),
        interp_T=float(interp_T[0]), interp_beta_max=float(interp_beta.max()),
        beta_step_max=float(beta_step.max()),
        beta_err_max=float(np.nanmax(d["beta_err"])),
        critical_support_loss_scale=(crit_scale if crit_scale is not None else np.nan),
        critical_support_loss_kind=(crit_kind if crit_kind is not None else ""),
    )
    for sc in SCALES:
        summary[f"status_scale_{sc:g}"] = res[sc]["status"]
    return d, summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=int(os.environ.get("S2_WORKERS", "64")))
    ap.add_argument("--max-combos", type=int, default=90)
    args = ap.parse_args()
    t0 = time.time()
    grid = load_grid().iloc[:args.max_combos].reset_index(drop=True)
    grid_args = [(i, float(r.delta), float(r.mu), float(r.U)) for i, r in grid.iterrows()]
    workers = max(1, args.workers)
    with Pool(processes=min(workers, len(grid_args))) as pool:
        prep = list(pool.map(root_prepare_task, grid_args))
    combos = [x[0] for x in prep]
    root_rows = [r for x in prep for r in x[1]]
    missing_rows = [r for x in prep for r in x[2]]
    pd.DataFrame(root_rows).to_csv(os.path.join(OUT, "stage2_roots.tsv"), sep="\t", index=False, float_format="%.12g")
    pd.DataFrame(missing_rows).to_csv(os.path.join(OUT, "stage2_missing_roots.tsv"), sep="\t", index=False, float_format="%.12g")
    miss_scen = []
    for rr in missing_rows:
        for fac, tag in ((0.5, "half"), (1.0, "full")):
            miss_scen.append(dict(combo_idx=rr["combo_idx"], delta=rr["delta"], mu=rr["mu"],
                                  U=rr["U"], scenario=f"sw_g{rr['g']:g}_{tag}",
                                  g=rr["g"], factor=fac,
                                  missing_reason=rr["missing_reason"]))
    pd.DataFrame(miss_scen, columns=["combo_idx", "delta", "mu", "U", "scenario",
                                     "g", "factor", "missing_reason"]).to_csv(
        os.path.join(OUT, "stage2_missing_scenarios.tsv"), sep="\t", index=False, float_format="%.12g")
    tasks = []
    for c in combos:
        for s in c["scenarios"]:
            tasks.append((c, s))
    print(f"scenario tasks: {len(tasks)}", flush=True)
    rows = []
    with Pool(processes=workers) as pool:
        for i, rr in enumerate(pool.imap_unordered(scenario_task, tasks, chunksize=1)):
            rows.extend(rr)
            if (i + 1) % 25 == 0:
                print(f"  tasks {i+1}/{len(tasks)} elapsed {time.time()-t0:.1f}s", flush=True)
    stat = pd.DataFrame(rows).sort_values(["combo_idx", "scenario", "log10Nc"]).reset_index(drop=True)
    stat.to_csv(os.path.join(OUT, "stage2_stationary.tsv"), sep="\t", index=False, float_format="%.12g")
    summaries = []; parts = []; sens_rows = []
    for (idx, scenario), d in stat.groupby(["combo_idx", "scenario"], sort=True):
        d2, s = summarize_case(d)
        parts.append(d2); summaries.append(s)
        for sc in SCALES:
            sens_rows.append(dict(combo_idx=int(idx), scenario=scenario, coupling_scale=sc,
                                  status=s[f"status_scale_{sc:g}"]))
    stat_aug = pd.concat(parts, ignore_index=True).sort_values(["combo_idx", "scenario", "log10Nc"])
    stat_aug.to_csv(os.path.join(OUT, "stage2_stationary.tsv"), sep="\t", index=False, float_format="%.12g")
    sumdf = pd.DataFrame(summaries).sort_values(["combo_idx", "scenario"]).reset_index(drop=True)
    sumdf.to_csv(os.path.join(OUT, "stage2_grid_classifications.tsv"), sep="\t", index=False, float_format="%.12g")
    sensdf = pd.DataFrame(sens_rows)
    sensdf.to_csv(os.path.join(OUT, "stage2_coupling_sensitivity.tsv"), sep="\t", index=False, float_format="%.12g")
    # Reproduce the eight audited reference classifications at baseline.
    base_rows = grid[(abs(grid.delta - 0.178) < 1e-12) &
                     (abs(grid.mu - 4.608702686559481e-9) < 1e-20) &
                     (abs(grid.U - 7.87e-6) < 1e-15)]
    assert len(base_rows) == 1
    bidx = int(base_rows.index[0]); brow = base_rows.iloc[0]
    combo, _, _ = root_prepare_task((bidx, float(brow.delta), float(brow.mu), float(brow.U)))
    gm = get_model(float(brow.delta), float(brow.mu), float(brow.U))
    ws_scen = dict(name="ws_only", kind="ws_only", g=0.0, factor=0.0,
                   lambda_rate=0.0, T_large_census=float(gm.fast_total()),
                   lambda_unc_rel=0.0, dT_dlambda_log=0.0)
    ws_rows = scenario_task((combo, ws_scen))
    d_ws, s_ws = summarize_case(pd.DataFrame(ws_rows))
    ref_summaries = sumdf[sumdf.combo_idx == bidx].copy()
    allsum = pd.concat([ref_summaries, pd.DataFrame([s_ws])], ignore_index=True)
    # align to Stage 1 reference table
    ref1 = pd.read_csv(os.path.join(STAGE1, "stage1_primary_classification.tsv"), sep="\t")
    order = ["permanent_g0.014", "permanent_g0.05", "permanent_g0.178",
             "sw_g0.05_half", "sw_g0.05_full", "sw_g0.178_half",
             "sw_g0.178_full", "ws_only"]
    allsum = allsum.set_index("scenario").reindex(order).reset_index()
    allsum["stage1_primary_status"] = ref1.set_index("scenario").reindex(order)["primary_status_abs_beta"].values
    allsum["stage1_old_one_sided_status"] = ref1.set_index("scenario").reindex(order)["old_one_sided_status"].values
    allsum["primary_matches_stage1"] = allsum["primary_status"] == allsum["stage1_primary_status"]
    allsum["old_one_sided_matches_stage1"] = allsum["old_one_sided_status"] == allsum["stage1_old_one_sided_status"]
    allsum.to_csv(os.path.join(OUT, "stage2_reference_baseline.tsv"), sep="\t", index=False, float_format="%.12g")
    # write design and compact metrics
    design = dict(
        stage=2, dialectic_run="d-20261229T121003-2056f532",
        parameters="90-combination Stage 1 grid: delta 0.08-0.28, mu 3.253e-9-1.17e-8, U 7.0e-6-8.75e-6",
        target_T=TARGET, beta_cap=BETA_CAP, beta_definition="d log T / d log Nc",
        nc_grid="45 points: 0.05 dex 1e8..1e9.5 plus 0.25 dex 1e9.75..1e13",
        scenarios="permanent g=0.014/.05/.178; half/full switching at g=.05/.178 where row-specific roots exist; missing roots recorded separately",
        roots="lambda_max(g) from generalized large-census limit; central midpoint of n=128,256,512,2048 extremes; rel halfrange propagates |dT/dloglambda|",
        classification="two-sided T<=0.01643 and |beta|<=0.1 with coherent uncertainty across dense 4001-point spline interval; old one-sided 0<=beta<=0.1 retained separately; correction sign retained separately",
        error_budget=dict(
            coupling="coherent conditional-slice coupling perturbation at scale s: |Delta T|<=s*3e-6 and |dDelta T/dlog10Nc|<=s*1e-6 in T, propagated with denominator interval and non-coupling T/beta corner bounds (beta uncertainty is not evaluated at nominal T); scales 0..1000x without treating calibrated",
            interpolation="switching floors T 2e-7, beta 2e-5; exact-control floors T 2e-5, beta 5e-5",
            p_quadrature="primary p moments n=32/24 with n=16/12 diagnostic; QS p quadrature n=4/4",
            truncation="high-Nc switching uses FV Nseg=16384 with conservative truncation floor 1e-6 (replacing the biased Chebyshev power-law fit over 512..8192); fixed N=160 Jacobi spectral at x<=9.5",
            root="n=128..2048 root halfrange times |dT/dloglambda| plus conservative 8x n512->n1024 Gauss-Legendre quadrature allowance (floor 1e-10)",
        ),
        reference="eight Stage 1 baseline classifications reproduced from the same generalized finite-population calculations",
        mixture="fixed-site mixture of copying-affected fraction f and mutation-only background; same f and parameters required across census interval",
        missing_roots_note="11 missing roots (10 at g=.05, 1 at g=.178) expanded to 22 explicitly missing switching scenarios; see stage2_missing_roots.tsv and stage2_missing_scenarios.tsv",
    )
    json.dump(design, open(os.path.join(OUT, "stage2_design.json"), "w"), indent=2)
    status_counts = sumdf.primary_status.value_counts().to_dict()
    old_counts = sumdf.old_one_sided_status.value_counts().to_dict()
    missing_scen = 2 * len(pd.DataFrame(missing_rows)) if len(missing_rows) else 0
    metrics = dict(
        defined_cases=int(len(sumdf)),
        roots_missing=int(len(missing_rows)),
        missing_scenarios=int(missing_scen),
        status_counts={str(k): int(v) for k, v in status_counts.items()},
        old_one_sided_counts={str(k): int(v) for k, v in old_counts.items()},
        all_reference_primary_match=bool(allsum.primary_matches_stage1.all()),
        all_reference_old_match=bool(allsum.old_one_sided_matches_stage1.all()),
        n_rows_stationary=int(len(stat_aug)),
    )
    json.dump(metrics, open(os.path.join(OUT, "stage2_metrics.json"), "w"), indent=2)
    print("summaries done in %.1fs" % (time.time() - t0), flush=True)
    print(allsum[["scenario", "primary_status", "stage1_primary_status",
                  "old_one_sided_status", "stage1_old_one_sided_status"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
