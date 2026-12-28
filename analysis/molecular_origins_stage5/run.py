#!/usr/bin/env python3
"""Stage 5 analysis: primary controls, orientation, exact reduction, thresholds, region."""
from __future__ import annotations
import json, math
from pathlib import Path
from functools import lru_cache
import numpy as np, pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm
import model as m

OUT = Path(__file__).resolve().parent
NCS = np.logspace(4, 13, 37)
LOGN = np.log(NCS); DLN = float(LOGN[1] - LOGN[0])
TARGET = m.TARGET_LEVEL


def fd_weights(nodes):
    n = len(nodes)
    A = np.vstack([np.asarray(nodes, float) ** k for k in range(n)])
    rhs = np.zeros(n); rhs[1] = 1.0
    return np.linalg.solve(A, rhs)


def fd_derivative_matrix(n):
    W = np.zeros((n, n))
    for i in range(n):
        if 2 <= i <= n - 3: idx = np.arange(i - 2, i + 3)
        elif i < 2: idx = np.arange(0, 5)
        else: idx = np.arange(n - 5, n)
        W[i, idx] = fd_weights(idx - i) / DLN
    return W

WFD = fd_derivative_matrix(len(NCS))


def log_beta(vals, W=WFD):
    return np.log(np.maximum(vals, 1e-300)) @ W.T


def ranges_from_mask(Ncs, mask):
    out = []; i = 0; n = len(mask)
    while i < n:
        if not mask[i]: i += 1; continue
        j = i
        while j + 1 < n and mask[j + 1]: j += 1
        out.append(dict(start_Nc=float(Ncs[i]), end_Nc=float(Ncs[j]),
                        start_log10Nc=float(math.log10(Ncs[i])),
                        end_log10Nc=float(math.log10(Ncs[j])),
                        n_points=int(j - i + 1),
                        extends_to_high_census=bool(j == n - 1)))
        i = j + 1
    return out


def load_raw_matrix(path, scenario, R=None):
    raw = pd.read_csv(path, sep="\t")
    d = raw[raw.scenario == scenario].sort_values(["Nc", "replicate"]).reset_index(drop=True)
    ncs = np.sort(d.Nc.unique())
    reps = max(int(d.groupby("Nc").size().max()), 1) if R is None else int(R)
    out = {}
    for col in ("mean_total", "mean_H", "mean_Q", "mean_QW", "mean_QS", "mean_p"):
        arr = d.pivot(index="Nc", columns="replicate", values=col).loc[ncs].to_numpy(float)
        out[col] = arr
    return ncs, out


def boot_curve(arr, B=256, seed=2026):
    """Bootstrap over replicate columns; same indices for all Nc in this curve."""
    rng = np.random.default_rng(seed)
    R = arr.shape[1]
    idx = rng.integers(0, R, size=(B, R))
    # arr[:, idx] -> (nNc,B,R); mean over R
    return arr[:, idx].mean(axis=2).T  # (B,nNc)


def process_primary():
    sim = pd.read_csv(OUT / "stage5_primary_predictions.tsv", sep="\t")
    rawpath = OUT / "stage5_primary_replicates.tsv"
    rows = []
    for sc in ["neutral", "ws_only", "single_W", "single_S", "dual", "dual_negative"]:
        ncs, raw = load_raw_matrix(rawpath, sc)
        assert np.allclose(ncs, NCS, rtol=1e-9)
        R = raw["mean_total"].shape[1]
        # point curves are replicate means
        T = raw["mean_total"].mean(axis=1); H = raw["mean_H"].mean(axis=1); Q = raw["mean_Q"].mean(axis=1)
        QW = raw["mean_QW"].mean(axis=1); QS = raw["mean_QS"].mean(axis=1); P = raw["mean_p"].mean(axis=1)
        seT = raw["mean_total"].std(axis=1, ddof=1) / math.sqrt(R)
        seH = raw["mean_H"].std(axis=1, ddof=1) / math.sqrt(R)
        seQ = raw["mean_Q"].std(axis=1, ddof=1) / math.sqrt(R)
        B = 256
        Tb = boot_curve(raw["mean_total"], B, 1001)
        Hb = boot_curve(raw["mean_H"], B, 1002)
        Qb = boot_curve(raw["mean_Q"], B, 1003)
        betaT = log_beta(T); betaTb = log_beta(Tb)
        betaH = log_beta(H); betaHb = log_beta(Hb)
        betaQ = log_beta(Q); betaQb = log_beta(Qb)
        # bands include point estimate
        def band(b, p):
            lo = np.minimum(np.percentile(b, 2.5, axis=0), p)
            hi = np.maximum(np.percentile(b, 97.5, axis=0), p)
            return lo, hi
        Tlo, Thi = band(Tb, T); Hlo, Hhi = band(Hb, H)
        Qlo, Qhi = band(Qb, Q); btlo, bthi = band(betaTb, betaT)
        bhlo, bhhi = band(betaHb, betaH); bqlo, bqhi = band(betaQb, betaQ)
        scen_meta = sim[sim.scenario == sc].sort_values("Nc").iloc[0]
        alpha = float(scen_meta.alpha); gamma = float(scen_meta.gamma); delta = float(scen_meta.delta)
        for i, Nc in enumerate(NCS):
            rows.append(dict(scenario=sc, alpha=alpha, gamma=gamma, delta=delta, Nc=float(Nc),
                M=0.2 * float(Nc), replicates=R,
                pi_total=float(T[i]), pi_H=float(H[i]), pi_Q=float(Q[i]),
                pi_QW=float(QW[i]), pi_QS=float(QS[i]), p=float(P[i]),
                se_total=float(seT[i]), se_H=float(seH[i]), se_Q=float(seQ[i]),
                pi_total_lo=float(Tlo[i]), pi_total_hi=float(Thi[i]),
                pi_H_lo=float(Hlo[i]), pi_H_hi=float(Hhi[i]),
                pi_Q_lo=float(Qlo[i]), pi_Q_hi=float(Qhi[i]),
                beta_pi_total=float(betaT[i]), beta_pi_total_lo=float(btlo[i]), beta_pi_total_hi=float(bthi[i]),
                beta_pi_H=float(betaH[i]), beta_pi_H_lo=float(bhlo[i]), beta_pi_H_hi=float(bhhi[i]),
                beta_pi_Q=float(betaQ[i]), beta_pi_Q_lo=float(bqlo[i]), beta_pi_Q_hi=float(bqhi[i])))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage5_predictions.tsv", sep="\t", index=False, float_format="%.12g")
    return df


def control_recovery(pred):
    rows = []
    for sc, kind in (("neutral", "neutral"), ("ws_only", "direct")):
        d = pred[pred.scenario == sc].sort_values("Nc")
        for _, rr in d.iterrows():
            p, e = m.s4.stage2_baseline(kind, float(rr.Nc))
            for comp, simv, sev, exv in (
                ("pi_total", rr.pi_total, rr.se_total, p["pi_total"]),
                ("pi_H", rr.pi_H, rr.se_H, p["pi_ch"]),
                ("pi_Q", rr.pi_Q, rr.se_Q, p["pi_co"])):
                rows.append(dict(scenario=sc, component=comp, Nc=float(rr.Nc),
                    exact=float(exv), sim=float(simv), se=float(sev),
                    rel_err=float((simv - exv) / exv) if exv != 0 else np.nan,
                    z=float((simv - exv) / sev) if sev > 0 else np.nan))
    rdf = pd.DataFrame(rows)
    rdf.to_csv(OUT / "stage5_control_recovery.tsv", sep="\t", index=False, float_format="%.12g")
    return rdf


def orientation_table(pred):
    rows = []
    for Nc in NCS:
        rp = pred[(pred.scenario == "dual") & np.isclose(pred.Nc, Nc)].iloc[0]
        rm = pred[(pred.scenario == "dual_negative") & np.isclose(pred.Nc, Nc)].iloc[0]
        rw = pred[(pred.scenario == "ws_only") & np.isclose(pred.Nc, Nc)].iloc[0]
        # average of equal persistent (+alpha,+gamma) and (-alpha,-gamma) sites;
        # by symmetry within-site diversity is identical for both signs.
        Qsite = 0.5 * (float(rp.pi_Q) + float(rm.pi_Q))
        He = m.class_H_exact(float(Nc))
        Qws = m.class_Q_ws_exact(float(Nc))
        P = 0.5 * (float(rp.p) + float(rm.p))
        Tpersist = He + Qsite
        Tevent = He + Qws
        Tpool = 2.0 * P * (1.0 - P) + ((1.0 - P) ** 2 + P ** 2) / 2.0
        rows.append(dict(Nc=float(Nc), H_exact=float(He),
            Q_plus=float(rp.pi_Q), Q_minus=float(rm.pi_Q),
            Q_within_site_average=float(Qsite),
            Q_eventwise_orientation_average=float(Qws),
            p_mean=float(P),
            total_within_site_average=float(Tpersist),
            total_eventwise_orientation_average=float(Tevent),
            total_pooled_frequency_diversity=float(Tpool),
            within_site_minus_pooled=float(Tpersist - Tpool),
            within_site_minus_eventwise=float(Tpersist - Tevent),
            sign_symmetry_diff=float(rp.pi_Q - rm.pi_Q),
            sign_symmetry_se=float(math.sqrt(rp.se_Q ** 2 + rm.se_Q ** 2))))
    odf = pd.DataFrame(rows)
    odf.to_csv(OUT / "stage5_orientation.tsv", sep="\t", index=False, float_format="%.12g")
    return odf


@lru_cache(maxsize=None)
def q1d(Nc, gamma):
    return m.q_s_exact_1d(0.2 * float(Nc), float(gamma))


@lru_cache(maxsize=None)
def T1d(Nc, gamma):
    return m.class_H_exact(float(Nc)) + q1d(Nc, gamma)


def beta1d_cont(Nc, gamma, h=1e-4):
    vals = [math.log(T1d(float(Nc) * math.exp(o * h), float(gamma))) for o in (-2, -1, 1, 2)]
    return (vals[0] - 8 * vals[1] + 8 * vals[2] - vals[3]) / (12 * h)


def threshold_roots():
    # endpoint root at finite grid high census Nc=1e13
    g_end = brentq(lambda g: T1d(1e13, g) - TARGET, 0.010, 0.020, xtol=1e-11, rtol=1e-12)
    # any simultaneous root: crossing T=cap with log-slope 0.1
    def beta_at_cap(g):
        ln = brentq(lambda x: T1d(math.exp(x), g) - TARGET,
                    math.log(1e4), math.log(1e13), xtol=1e-10, rtol=1e-11)
        return beta1d_cont(math.exp(ln), g), math.exp(ln)
    g_any = brentq(lambda g: beta_at_cap(g)[0] - 0.1, 0.011, g_end - 1e-4, xtol=1e-10, rtol=1e-11)
    b_cap, N_cap = beta_at_cap(g_any)
    # asymptotic/infinite limit for gamma threshold using deterministic p, v
    def T_inf(g):
        return m.deterministic_fixed_point(0.0, g)["total"]
    g_inf = brentq(lambda g: T_inf(g) - TARGET, 0.010, 0.020, xtol=1e-11, rtol=1e-12)
    return dict(gamma_any_min=float(g_any), Nc_at_any_cross=float(N_cap),
                beta_at_any_cross=float(b_cap),
                gamma_endpoint_min=float(g_end), gamma_infinite_limit_min=float(g_inf))


def exact1d_table():
    gammas = [0.005, 0.010, 0.012, 0.013, 0.0132, 0.0134, 0.0135,
              0.0136, 0.014, 0.016, 0.020, 0.050, 0.100, 0.178, 0.300, 0.500]
    rows = []
    for g in gammas:
        det = m.deterministic_fixed_point(0.0, g)
        for Nc in NCS:
            T = T1d(Nc, g); H = m.class_H_exact(Nc); Q = q1d(Nc, g)
            b = beta1d_cont(Nc, g)
            rows.append(dict(gamma=g, alpha=0.0, Nc=float(Nc), M=0.2 * float(Nc),
                H_exact=float(H), Q_reduced_1d=float(Q), T_reduced_1d=float(T),
                beta_total_reduced=float(b),
                level_ok_reduced=bool(T <= TARGET),
                beta_ok_reduced=bool(-1e-12 <= b <= 0.1),
                simultaneous_reduced=bool(T <= TARGET and -1e-12 <= b <= 0.1),
                T_inf=float(det["total"]), H_inf=float(det["H"]),
                Q_inf=float(det["Q"]), p_inf=float(det["p"]),
                v_inf=float(det["v"]), uW_inf=float(det["u_W"]),
                residual_det=float(det["residual"])))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage5_exact_1d.tsv", sep="\t", index=False, float_format="%.12g")
    return df


def preference_region(root):
    alpha_vals = [-0.5, -0.3, -0.178, -0.1, -0.05, -0.02, -0.013, 0.0,
                  0.013, 0.02, 0.05, 0.1, 0.178, 0.3, 0.5]
    gamma_vals = [-0.5, -0.3, -0.178, -0.1, -0.05, -0.02, -0.014, -0.0135,
                  -0.013, -0.01, -0.005, 0.0, 0.005, 0.01, 0.013, 0.0135,
                  0.014, 0.02, 0.05, 0.1, 0.178, 0.3, 0.5]
    rows = []
    for a in alpha_vals:
        for g in gamma_vals:
            ag = abs(a); gg = abs(g); mb = max(ag, gg)
            admissible = bool(mb <= 0.5 + 1e-15)
            rows.append(dict(alpha=a, gamma=g, abs_alpha=ag, abs_gamma=gg,
                max_abs_bias=mb, admissible=admissible,
                any_simultaneous_reduced=bool(gg >= root["gamma_any_min"] and gg > 0),
                high_endpoint_reduced=bool(gg >= root["gamma_endpoint_min"] and gg > 0),
                alpha_effect_note="class H independent of alpha,gamma; alpha affects only within-W class Q (~suppressed by (1-p)^2 at plateau Nc)"))
    rdf = pd.DataFrame(rows)
    rdf.to_csv(OUT / "stage5_preference_region.tsv", sep="\t", index=False, float_format="%.12g")
    return rdf


def range_table(exactdf):
    rows = []
    for g in sorted(exactdf.gamma.unique()):
        d = exactdf[exactdf.gamma == g].sort_values("Nc").reset_index(drop=True)
        T = d.T_reduced_1d.to_numpy(); b = d.beta_total_reduced.to_numpy()
        mask = (T <= TARGET) & (b >= -1e-12) & (b <= 0.1)
        rs = ranges_from_mask(d.Nc.to_numpy(), mask)
        det = d.iloc[0]
        sub = exactdf[exactdf.gamma == g]
        # max contiguous length in log10 Nc and endpoint flag
        lengths = [r["end_log10Nc"] - r["start_log10Nc"] for r in rs]
        rows.append(dict(gamma=float(g), alpha=0.0, max_abs_bias=float(g),
            n_qualifying=int(mask.sum()), n_ranges=len(rs),
            longest_log10_span=(max(lengths) if lengths else 0.0),
            extends_to_high_census=bool(any(r["extends_to_high_census"] for r in rs)),
            T_inf=float(det.T_inf), Q_inf=float(det.Q_inf),
            ranges_json=json.dumps(rs, separators=(",", ":"))))
    rdf = pd.DataFrame(rows)
    rdf.to_csv(OUT / "stage5_qualifying_ranges.tsv", sep="\t", index=False, float_format="%.12g")
    return rdf


def region_scan_summary(root):
    tp = pd.read_csv(OUT / "stage5_threshold_predictions.tsv", sep="\t")
    rows = []
    for sc, d in tp.groupby("scenario"):
        d = d.sort_values("Nc").reset_index(drop=True)
        a = float(d.alpha.iloc[0]); g = float(d.gamma.iloc[0])
        T = d.mean_total.to_numpy(); b = log_beta(T)
        mask = (T <= TARGET) & (b >= -1e-9) & (b <= 0.1)
        rs = ranges_from_mask(d.Nc.to_numpy(), mask)
        # reduced prediction at same gamma (alpha independent at high Nc)
        if abs(g) > 0:
            # Reduced p=1 S-class model is a high-class-dominance approximation;
            # restrict relative-error diagnostic to Nc>=1e8 where it is used for
            # threshold/range classification (low-Nc full MC has p far from 1).
            hi = d.Nc.to_numpy() >= 1e8
            Tr = np.array([T1d(x, abs(g)) for x in d.Nc[hi]])
            rel = np.abs(T[hi] - Tr) / np.maximum(Tr, 1e-30)
            max_rel = float(rel.max()); mean_rel = float(rel.mean())
        else:
            max_rel = np.nan; mean_rel = np.nan
        rows.append(dict(scenario=sc, alpha=a, gamma=g,
            max_abs_bias=max(abs(a), abs(g)),
            n_level_mc=int((T <= TARGET).sum()),
            n_beta_mc=int(((b >= -1e-9) & (b <= 0.1)).sum()),
            n_simultaneous_mc=int(mask.sum()),
            ranges_mc_json=json.dumps(rs, separators=(",", ":")),
            reduced_rel_err_max=max_rel, reduced_rel_err_mean=mean_rel,
            reduced_rel_err_scope="Nc>=1e8 (high-class-dominance reduced model)",
            any_simultaneous_reduced=bool(abs(g) >= root["gamma_any_min"] and abs(g) > 0),
            high_endpoint_reduced=bool(abs(g) >= root["gamma_endpoint_min"] and abs(g) > 0)))
    rdf = pd.DataFrame(rows)
    rdf.to_csv(OUT / "stage5_region_scan_summary.tsv", sep="\t", index=False, float_format="%.12g")
    return rdf


def anchor_separation():
    """Benchmark-only vs auxiliary control-anchored conditional target profile.

    The auxiliary anchor is the Stage-4 style profile: starts at matched focal
    W/S-only diversity at Nc=1e4, grows at log-log slope at most 0.1 and never
    exceeds the matched W/S-only baseline or the 0.01643 cap.  In Stage 5 the
    within-class bias cannot alter class heterozygosity H; therefore whenever
    anchor_target < H_exact no admissible within-class copying can reach it.
    """
    rows = []
    Tws = np.array([m.class_Q_ws_exact(Nc) + m.class_H_exact(Nc) for Nc in NCS])
    H = np.array([m.class_H_exact(Nc) for Nc in NCS])
    target = np.empty_like(Tws); target[0] = Tws[0]
    dz = float(LOGN[1] - LOGN[0])
    for i in range(1, len(NCS)):
        target[i] = min(Tws[i], TARGET, target[i-1] * math.exp(0.1 * dz))
    for i, Nc in enumerate(NCS):
        rows.append(dict(Nc=float(Nc), T_ws_only=float(Tws[i]), H_exact=float(H[i]),
            min_possible_total_within_class=float(H[i]),
            anchor_target=float(target[i]),
            anchor_feasible_within_class=bool(H[i] <= target[i] + 1e-15),
            anchor_gap_min_possible=float(H[i] - target[i]),
            note="conditional auxiliary anchor; not benchmark-only"))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage5_anchor_separation.tsv", sep="\t", index=False, float_format="%.12g")
    return df


def _cross_down(y, level, logn):
    for i in range(len(y) - 1):
        y1 = y[i] - level; y2 = y[i + 1] - level
        if y1 > 0.0 and y2 <= 0.0:
            return float(logn[i] + (logn[i + 1] - logn[i]) * (-y1) / (y2 - y1))
    return np.nan


def _cross_up(y, level, logn):
    for i in range(len(y) - 1):
        y1 = y[i] - level; y2 = y[i + 1] - level
        if y1 <= 0.0 and y2 > 0.0:
            return float(logn[i] + (logn[i + 1] - logn[i]) * (-y1) / (y2 - y1))
    return np.nan


def _beta_at_cross(T, beta, level, logn, direction="up"):
    x = _cross_up(T, level, logn) if direction == "up" else _cross_down(T, level, logn)
    if not np.isfinite(x):
        return np.nan
    return float(np.interp(x, logn, beta))


def derivative_range_validation():
    """Validate coarse 5-point elasticity discretization and range-estimator noise floor."""
    logn = np.log10(NCS)
    B = 256
    gam = m.DELTA
    Tred = np.array([T1d(Nc, gam) for Nc in NCS])
    beta_cont = np.array([beta1d_cont(Nc, gam) for Nc in NCS])
    beta_grid = log_beta(Tred)
    idx1e7 = int(np.argmin(np.abs(NCS - 1e7)))
    # crossing beta=0.1: continuous root vs coarse-grid interpolation
    def bcont(Nc):
        return beta1d_cont(float(Nc), gam)
    cont_cross = float(brentq(lambda x: bcont(x) - 0.1, 1e5, 1e9, xtol=1e-12, rtol=1e-12))
    grid_cross_log = _cross_down(beta_grid, 0.1, logn)
    grid_cross = 10.0 ** grid_cross_log if np.isfinite(grid_cross_log) else np.nan
    # Noise injection into the known reduced gamma=.178 curve using actual relative MC
    # deviations from single_S primary replicates.
    ncs, arr = load_raw_matrix(OUT / "stage5_primary_replicates.tsv", "single_S")
    vals = arr["mean_total"]
    mean = vals.mean(axis=1)
    dev = vals / mean[:, None] - 1.0
    rng = np.random.default_rng(8801)
    R = vals.shape[1]
    idx = rng.integers(0, R, size=(B, R))
    Tn = Tred[None, :] * (1.0 + dev[:, idx].mean(axis=2).T)
    bn = log_beta(Tn)
    def longest(mask):
        best = 0.0; i = 0; n = len(mask)
        while i < n:
            if not mask[i]: i += 1; continue
            j = i
            while j + 1 < n and mask[j + 1]: j += 1
            best = max(best, float(logn[j] - logn[i])); i = j + 1
        return best
    spans = np.array([longest((Tn[k] <= TARGET) & (bn[k] >= 0.0) & (bn[k] <= 0.1)) for k in range(B)])
    ep = np.mean((Tn[:, -1] <= TARGET) & (bn[:, -1] >= 0.0) & (bn[:, -1] <= 0.1))
    rows = [
      dict(diagnostic="reduced_gamma0178_beta_Nc1e7", value_continuous=float(beta_cont[idx1e7]),
           value_grid5=float(beta_grid[idx1e7]), difference=float(beta_grid[idx1e7]-beta_cont[idx1e7]),
           note="coarse 37-point 5-point stencil vs continuous analytic derivative"),
      dict(diagnostic="reduced_gamma0178_beta01_crossing_Nc", value_continuous=float(cont_cross),
           value_grid5=float(grid_cross), difference=float(grid_cross-cont_cross),
           note="crossing location from continuous analytic vs coarse-grid 5-point derivative"),
      dict(diagnostic="noise_injected_reduced_gamma0178_span", value_continuous=6.25,
           value_grid5=float(np.median(spans)), difference=float(np.percentile(spans,97.5)),
           note=f"true noise-free reduced span 6.25; injected-MC relative noise longest-span median {np.median(spans):.3f}, q025 {np.percentile(spans,2.5):.3f}, q975 {np.percentile(spans,97.5):.3f}, endpoint prob {ep:.3f}; demonstrates fragmentation noise floor"),
    ]
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage5_derivative_validation.tsv", sep="\t", index=False, float_format="%.12g")
    return df


def level_threshold_validation():
    """Separate level-only endpoint thresholds from simultaneous qualification; quantify rescaling shift."""
    Nc = 1e13
    M_actual = 0.2 * Nc
    bmax = max(m.DELTA, abs(0.0), abs(0.014))
    M_sim = max(1000, int(math.ceil(M_actual * 2.0 * m.U * m.DELTA / 0.03)))
    mu_sim = M_actual * m.MU / M_sim
    u_sim = M_actual * m.U / M_sim
    def rescaled_total(gamma):
        B = m.bias_matrix(0.0, gamma, m.DELTA)
        x = np.array([0.25, 0.25, 0.25, 0.25])
        for _ in range(200000):
            ev = m.copy_event_map(x, B)
            y = (1.0 - u_sim) * x + u_sim * ev
            y = (1.0 - 4.0 * mu_sim / 3.0) * y + mu_sim / 3.0
            y = y / y.sum()
            if np.max(np.abs(y - x)) < 1e-14:
                x = y; break
            x = y
        p = x[2] + x[3]
        return 2.0 * p * (1.0 - p) + 2.0 * (x[0] * x[1] + x[2] * x[3])
    cont_root = brentq(lambda g: m.deterministic_fixed_point(0.0, g)["total"] - TARGET,
                       0.013, 0.014, xtol=1e-12, rtol=1e-12)
    resc_root = brentq(lambda g: rescaled_total(g) - TARGET,
                       0.013, 0.014, xtol=1e-12, rtol=1e-12)
    shift = float(resc_root - cont_root)
    return dict(
        level_only_continuous_deterministic_root=float(cont_root),
        level_only_rescaled_deterministic_root=float(resc_root),
        level_only_rescaling_systematic_shift=shift,
        level_only_rescaled_M_sim=int(M_sim), level_only_mu_sim=float(mu_sim), level_only_u_sim=float(u_sim),
        note="level-only endpoint threshold from T(endpoint)=0.01643; rescaling deterministic map equilibrium shifts root by ~1.03e-6, larger than analytic weighted fit SE 5.65e-7; simultaneous endpoint qualification also requires 0<=beta<=0.1 and is assessed separately via endpoint beta bootstrap probabilities/uncertainty, not by this level-only root")


def supported95_all_scenarios():
    """Pointwise 95%-band qualification map across all 43 preference-scan scenarios."""
    raw = pd.read_csv(OUT / "stage5_threshold_replicates.tsv", sep="\t")
    rows = []
    for idx, sc in enumerate(sorted(raw.scenario.unique())):
        d = raw[raw.scenario == sc]
        ncs = np.sort(d.Nc.unique())
        T = d.pivot(index="Nc", columns="replicate", values="mean_total").loc[ncs].to_numpy(float)
        mean = T.mean(axis=1); R = T.shape[1]
        Tb = boot_curve(T, 128, 8200 + idx)
        bb = log_beta(Tb)
        lo = np.percentile(bb, 2.5, axis=0); hi = np.percentile(bb, 97.5, axis=0)
        thi = np.percentile(Tb, 97.5, axis=0)
        mask = (thi <= TARGET) & (lo >= 0.0) & (hi <= 0.1)
        logn = np.log10(ncs)
        idxs = np.where(mask)[0]
        adj_pairs = int(np.sum(np.diff(idxs) == 1)) if len(idxs) > 1 else 0
        spans = []
        i = 0
        while i < len(idxs):
            j = i
            while j + 1 < len(idxs) and idxs[j + 1] == idxs[j] + 1: j += 1
            spans.append(float(logn[idxs[j]] - logn[idxs[i]])); i = j + 1
        rows.append(dict(scenario=sc,
            alpha=float(d.alpha.iloc[0]), gamma=float(d.gamma.iloc[0]),
            n_points=int(mask.sum()), n_adjacent_pairs=adj_pairs,
            longest_span=float(max(spans)) if spans else 0.0,
            endpoint_supported=bool(mask[-1]),
            log10_points_json=json.dumps([float(x) for x in logn[mask]], separators=(",",":"))))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage5_supported95_all.tsv", sep="\t", index=False, float_format="%.12g")
    return df


def _local_cross_down(beta, logn, level=0.1):
    for i in range(len(beta) - 1):
        y1 = beta[i] - level; y2 = beta[i + 1] - level
        if y1 > 0.0 and y2 <= 0.0:
            return float(logn[i] + (logn[i + 1] - logn[i]) * (-y1) / (y2 - y1))
    return np.nan


def _local_fd_matrix(n, dln):
    W = np.zeros((n, n))
    for i in range(n):
        if 2 <= i <= n - 3: idx = np.arange(i - 2, i + 3)
        elif i < 2: idx = np.arange(0, 5)
        else: idx = np.arange(n - 5, n)
        W[i, idx] = fd_weights(idx - i) / dln
    return W


def crossing_calibration(range_unc=None):
    """Calibrated beta=0.1 crossing from local 0.1-dex fine-grid simulations."""
    rawpath = OUT / "stage5_crossing_validation_replicates.tsv"
    if not rawpath.exists():
        return pd.DataFrame()
    raw = pd.read_csv(rawpath, sep="\t")
    gammas = {"single_S_ref": m.DELTA, "dual_ref": m.DELTA, "gamma_0135": 0.0135,
              "gamma_0140": 0.014, "gamma_0200": 0.020, "gamma_0500": 0.050}
    rows = []
    for idx, sc in enumerate(["single_S_ref", "dual_ref", "gamma_0135",
                               "gamma_0140", "gamma_0200", "gamma_0500"]):
        d = raw[raw.scenario == sc]
        ncs = np.sort(d.Nc.unique())
        logn = np.log10(ncs); log10 = logn
        dln = (log10[1] - log10[0]) * math.log(10.0)
        W = _local_fd_matrix(len(ncs), dln)
        vals = d.pivot(index="Nc", columns="replicate", values="mean_total").loc[ncs].to_numpy(float)
        R = vals.shape[1]; mean = vals.mean(axis=1)
        beta = np.log(mean) @ W.T
        B = 256
        Tb = boot_curve(vals, B, 9000 + idx); bb = np.log(Tb) @ W.T
        cross = _local_cross_down(beta, log10)
        cs = np.array([_local_cross_down(bb[k], log10) for k in range(B)])
        gamma = gammas[sc]
        red_cross = brentq(lambda z: beta1d_cont(z, gamma) - 0.1, 1e5, 1e9,
                           xtol=1e-12, rtol=1e-12)
        red_log = math.log10(red_cross)
        Tred = np.array([T1d(x, gamma) for x in ncs])
        bred = np.log(Tred) @ W.T
        red_local = _local_cross_down(bred, log10)
        disc = float(abs(red_local - red_log))
        # noise injection: observed relative MC deviations around reduced local curve
        dev = vals / mean[:, None] - 1.0
        rng = np.random.default_rng(9300 + idx)
        jj = rng.integers(0, R, size=(B, R))
        Tn = Tred[None, :] * (1.0 + dev[:, jj].mean(axis=2).T)
        bn = np.log(Tn) @ W.T
        cin = np.array([_local_cross_down(bn[k], log10) for k in range(B)])
        q_mc = [float(x) for x in np.nanpercentile(cs, [2.5, 50, 97.5])]
        q_in = [float(x) for x in np.nanpercentile(cin, [2.5, 50, 97.5])]
        inj_cover = bool(q_in[0] <= red_log <= q_in[2])
        lo = min(q_mc[0], red_log - disc, q_in[0])
        hi = max(q_mc[2], red_log + disc, q_in[2])
        # conditional upper span if level remains below cap or up to calibrated simultaneous-band level crossing
        level_always = True; lvl_hi = np.nan
        if range_unc is not None:
            rr = range_unc[range_unc.scenario == sc]
            if len(rr):
                level_always = bool(rr.iloc[0].level_always_below_point)
                if not level_always:
                    lvl_hi = float(rr.iloc[0].level_cross_cal_upper)
        if level_always:
            upper_span = float(13.0 - lo)
        elif np.isfinite(lvl_hi):
            upper_span = float(max(0.0, lvl_hi - lo))
        else:
            upper_span = np.nan
        rows.append(dict(scenario=sc, gamma=gamma, local_spacing_dex=float(log10[1]-log10[0]),
            crossing_point_log10Nc=float(cross),
            boot_q025=q_mc[0], boot_median=q_mc[1], boot_q975=q_mc[2],
            reduced_continuous_log10Nc=float(red_log),
            reduced_local_grid_log10Nc=float(red_local),
            discretization_error_dex=disc,
            local_minus_reduced_dex=float(cross-red_log),
            noise_injection_q025=q_in[0], noise_injection_median=q_in[1], noise_injection_q975=q_in[2],
            noise_injection_bias_dex=float(q_in[1]-red_log),
            noise_injection_covers_reduced=inj_cover,
            calibrated_bound_low=float(lo), calibrated_bound_high=float(hi),
            conditional_span_lower_bound=0.0,
            conditional_span_upper_bound=upper_span,
            conditional_span_note="upper assumes beta remains in [0,0.1] from calibrated crossing to endpoint/level crossing; lower=0 because plateau sign unresolved"))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage5_crossing_calibration.tsv", sep="\t", index=False, float_format="%.12g")
    return df


def supported95_finegrid():
    """Pointwise 95% band qualification on R1024 local fine-grid data."""
    raw = pd.read_csv(OUT / "stage5_crossing_validation_replicates.tsv", sep="\t")
    gammas = {"single_S_ref": m.DELTA, "dual_ref": m.DELTA, "gamma_0135": 0.0135,
              "gamma_0140": 0.014, "gamma_0200": 0.020, "gamma_0500": 0.050}
    rows = []
    for idx, sc in enumerate(["single_S_ref", "dual_ref", "gamma_0135",
                               "gamma_0140", "gamma_0200", "gamma_0500"]):
        d = raw[raw.scenario == sc]; ncs = np.sort(d.Nc.unique())
        logn = np.log10(ncs); dln = (logn[1]-logn[0])*math.log(10.0)
        W = _local_fd_matrix(len(ncs), dln)
        vals = d.pivot(index="Nc", columns="replicate", values="mean_total").loc[ncs].to_numpy(float)
        B = 2048
        Tb = boot_curve(vals, B, 13000 + idx); bb = np.log(Tb) @ W.T
        lo = np.percentile(bb, 2.5, axis=0); hi = np.percentile(bb, 97.5, axis=0)
        thi = np.percentile(Tb, 97.5, axis=0)
        mask = (thi <= TARGET) & (lo >= 0.0) & (hi <= 0.1)
        inds = np.where(mask)[0]
        joint = float(np.mean((Tb[:, inds] <= TARGET).all(axis=1) &
                              (bb[:, inds] >= 0.0).all(axis=1) &
                              (bb[:, inds] <= 0.1).all(axis=1))) if len(inds) >= 2 else np.nan
        pts = [{"log10Nc": float(logn[i]), "beta_lo": float(lo[i]), "beta_hi": float(hi[i])}
               for i in inds]
        spans = []
        if len(inds) >= 2:
            i = 0
            while i < len(inds):
                j = i
                while j + 1 < len(inds) and inds[j + 1] == inds[j] + 1: j += 1
                spans.append(float(logn[inds[j]] - logn[inds[i]])); i = j + 1
        rows.append(dict(scenario=sc, gamma=gammas[sc], n_points=int(len(inds)),
            n_adjacent_pairs=int(np.sum(np.diff(inds) == 1)) if len(inds) > 1 else 0,
            longest_adjacent_span=float(max(spans)) if spans else 0.0,
            endpoint_supported=bool(mask[-1]),
            joint_qual_prob=joint,
            points_json=json.dumps(pts, separators=(",", ":"))))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage5_supported95_finegrid.tsv", sep="\t", index=False, float_format="%.12g")
    return df


def level_duration_calibration(range_unc, ccal):
    """Validate simultaneous-band level crossing and conditional duration bounds under noise injection."""
    gamma = 0.0135
    X = NCS; logn = np.log10(X)
    Tred = np.array([T1d(x, gamma) for x in X])
    true_start = math.log10(brentq(lambda z: beta1d_cont(z, gamma) - 0.1, 1e5, 1e9,
                                   xtol=1e-12, rtol=1e-12))
    true_end = math.log10(brentq(lambda z: T1d(z, gamma) - TARGET, 1e4, 1e13,
                                 xtol=1e-12, rtol=1e-12))
    true_span = true_end - true_start
    ncs, arr = load_raw_matrix(OUT / "stage5_range_validation_replicates.tsv", "gamma_0135")
    vals = arr["mean_total"]; R = vals.shape[1]
    mean = vals.mean(axis=1); dev = vals / mean[:, None] - 1.0
    rr = range_unc[range_unc.scenario == "gamma_0135"].iloc[0]
    zsim = float(rr.level_cross_sim_z)
    lvl_lo = float(rr.level_cross_cal_lower); lvl_hi = float(rr.level_cross_cal_upper)
    start_lo = float(ccal[ccal.scenario == "gamma_0135"].iloc[0].calibrated_bound_low)
    dur_bound = float(lvl_hi - start_lo)
    rng = np.random.default_rng(404); E = 500
    def crossup(y):
        for i in range(len(y) - 1):
            y1 = y[i] - TARGET; y2 = y[i + 1] - TARGET
            if y1 <= 0.0 and y2 > 0.0:
                return float(logn[i] + (logn[i + 1] - logn[i]) * (-y1) / (y2 - y1))
        return np.nan
    cov_lvl = []; cov_dur = []
    for _ in range(E):
        idx = rng.integers(0, R, size=(len(X), R))
        syn = Tred[:, None] * (1.0 + np.take_along_axis(dev, idx, axis=1))
        mn = syn.mean(axis=1); se = syn.std(axis=1, ddof=1) / math.sqrt(R)
        cu = crossup(mn + zsim * se); cl = crossup(mn - zsim * se)
        lo_b = cu if np.isfinite(cu) else float(logn[0])
        hi_b = cl if np.isfinite(cl) else float(logn[-1])
        cov_lvl.append(lo_b <= true_end <= hi_b)
        cov_dur.append((hi_b - start_lo) >= true_span)
    ev = [dict(calibration_target="level_crossing_gamma0135", true_value=true_end,
               interval_low=lvl_lo, interval_high=lvl_hi,
               empirical_coverage=float(np.mean(cov_lvl)), n_experiments=E,
               method="simultaneous Bonferroni normal band z=norm.ppf(1-0.025/37), crossing of U/L bands"),
          dict(calibration_target="duration_gamma0135_upper", true_value=true_span,
               interval_low=0.0, interval_high=dur_bound,
               empirical_coverage=float(np.mean(cov_dur)), n_experiments=E,
               method="conditional span upper = simultaneous-band level crossing upper - calibrated crossing lower; lower=0")]
    return dict(table=pd.DataFrame(ev), true_start=float(true_start), true_end=float(true_end),
                true_span=float(true_span), z_sim=zsim, level_bounds=[lvl_lo, lvl_hi],
                duration_upper=dur_bound, level_coverage=float(np.mean(cov_lvl)),
                duration_coverage=float(np.mean(cov_dur)), E=E)


def endpoint_threshold_calibration():
    """Correct interpolation bias and validate endpoint level-threshold coverage under noise injection."""
    use = np.array([0.0132, 0.0134, 0.0135, 0.0136])
    M_actual = 0.2 * 1e13
    M_sim = max(1000, int(math.ceil(M_actual * 2.0 * m.U * m.DELTA / 0.03)))
    mu_sim = M_actual * m.MU / M_sim; u_sim = M_actual * m.U / M_sim
    def rt(gamma):
        B = m.bias_matrix(0.0, gamma, m.DELTA); x = np.array([0.25]*4)
        for _ in range(200000):
            ev = m.copy_event_map(x, B)
            y = (1 - u_sim) * x + u_sim * ev
            y = (1 - 4*mu_sim/3) * y + mu_sim/3; y = y / y.sum()
            if np.max(np.abs(y - x)) < 1e-14: x = y; break
            x = y
        p = x[2] + x[3]
        return 2*p*(1-p) + 2*(x[0]*x[1] + x[2]*x[3])
    Tdet = np.array([rt(g) for g in use])
    true = brentq(lambda g: rt(g) - TARGET, 0.013, 0.014, xtol=1e-12, rtol=1e-12)
    raw = pd.read_csv(OUT / "stage5_threshold_replicates.tsv", sep="\t")
    devs = []; means = []
    for g in use:
        sub = raw[(raw.scenario == f"a0_g{g:.4f}") & (raw.Nc > 9e12)]
        ar = sub.pivot(index="Nc", columns="replicate", values="mean_total").loc[:, sub.replicate.unique()].to_numpy(float)[0]
        devs.append(ar / ar.mean() - 1.0); means.append(float(ar.mean()))
    Xmat = np.vstack([np.ones(4), use]).T
    P = np.linalg.pinv(Xmat)
    def rv(T): return (TARGET - (T @ P[0])) / (T @ P[1])
    bias = float(rv(Tdet) - true)
    point_raw = float(rv(np.array(means)))
    point_corr = float(point_raw - bias)
    B = 256; rng = np.random.default_rng(7200)
    boot_roots = []
    for j in range(4):
        ar = np.array([[x] for x in devs[j]])
        idx = rng.integers(0, 64, size=(B, 64))
        vals = Tdet[j] * (1.0 + devs[j][idx].mean(axis=1))
        if j == 0: Tb = np.empty((B, 4))
        Tb[:, j] = vals
    er = rv(Tb)
    boot_sd = float(np.std(er, ddof=1))
    k = 2.2
    lo = float(point_corr - k * boot_sd); hi = float(point_corr + k * boot_sd)
    q_r = np.percentile(er, [2.5, 97.5]); q_c = q_r - bias
    # noise-injection validation E=1000 B=256
    rng = np.random.default_rng(303); E = 1000; Bv = 256
    cov_raw = []; cov_corr = []; cov_cal = []
    for _ in range(E):
        synraw = [Tdet[j] * (1.0 + devs[j][rng.integers(0, 64, size=64)]) for j in range(4)]
        est = float(rv(np.array([sv.mean() for sv in synraw])) - bias)
        vals = np.stack([synraw[j][rng.integers(0, 64, size=(Bv, 64))].mean(axis=1)
                         for j in range(4)], axis=1)
        rts = rv(vals); q = np.percentile(rts, [2.5, 97.5])
        cov_raw.append(float(q[0] <= true <= q[1]))
        cov_corr.append(float((q[0] - bias) <= true <= (q[1] - bias)))
        cov_cal.append(float(abs(est - true) <= k * np.std(rts, ddof=1)))
    out = dict(unweighted_linear_root_deterministic=float(rv(Tdet)), actual_rescaled_root=float(true),
               interpolation_bias=bias, mc_point_root_raw=point_raw, mc_point_root_corrected=point_corr,
               bootstrap_sd=boot_sd, multiplier=k, calibrated_interval=[lo, hi],
               bias_corrected_percentile_interval=[float(q_c[0]), float(q_c[1])],
               raw_percentile_interval=[float(q_r[0]), float(q_r[1])],
               noise_injection_experiments=E, inner_bootstrap=Bv,
               coverage_raw_percentile=float(np.mean(cov_raw)),
               coverage_bias_corrected_percentile=float(np.mean(cov_corr)),
               coverage_calibrated_normal=float(np.mean(cov_cal)),
               calibration_note="level-only endpoint threshold; rescaling systematic root0.013511041; simultaneous endpoint qualification requires beta in[0,.1] and remains unresolved")
    return out


def range_uncertainty(root_global):
    """Full-model bootstrap uncertainty for crossing positions, durations and endpoint qualification."""
    logn = np.log10(NCS)
    B = 256
    cases = [
        ("single_S_ref", OUT / "stage5_primary_replicates.tsv", "single_S", 0.0, m.DELTA),
        ("dual_ref", OUT / "stage5_primary_replicates.tsv", "dual", m.DELTA, m.DELTA),
        ("gamma_0135", OUT / "stage5_range_validation_replicates.tsv", "gamma_0135", 0.0, 0.0135),
        ("gamma_0140", OUT / "stage5_range_validation_replicates.tsv", "gamma_0140", 0.0, 0.0140),
        ("gamma_0200", OUT / "stage5_range_validation_replicates.tsv", "gamma_0200", 0.0, 0.0200),
        ("gamma_0500", OUT / "stage5_range_validation_replicates.tsv", "gamma_0500", 0.0, 0.0500),
    ]
    red_ranges = {}
    if (OUT / "stage5_qualifying_ranges.tsv").exists():
        rr = pd.read_csv(OUT / "stage5_qualifying_ranges.tsv", sep="\t")
        for _, r in rr.iterrows():
            red_ranges[round(float(r.gamma), 6)] = float(r.longest_log10_span)
    rows = []
    for idx, (name, rawfile, rawsc, alpha, gamma) in enumerate(cases):
        ncs, arr = load_raw_matrix(rawfile, rawsc)
        assert np.allclose(ncs, NCS, rtol=1e-9)
        T = arr["mean_total"].mean(axis=1); beta = log_beta(T)
        se_T = arr["mean_total"].std(axis=1, ddof=1) / math.sqrt(arr["mean_total"].shape[1])
        zsim = float(norm.ppf(1.0 - 0.025 / len(NCS)))
        level_cal_lower = _cross_up(T + zsim * se_T, TARGET, logn)
        level_cal_upper = _cross_up(T - zsim * se_T, TARGET, logn)
        Tb = boot_curve(arr["mean_total"], B, 6000 + idx)
        bb = log_beta(Tb)
        def longest(mask):
            best = 0.0; best_start = np.nan; best_end = np.nan; best_endpoint = False; nonempty = False
            i = 0; n = len(mask)
            while i < n:
                if not mask[i]: i += 1; continue
                nonempty = True; j = i
                while j + 1 < n and mask[j + 1]: j += 1
                span = logn[j] - logn[i]
                if span > best or (span == best and best == 0.0 and not np.isfinite(best_start)):
                    best = span; best_start = logn[i]; best_end = logn[j]; best_endpoint = (j == n - 1)
                i = j + 1
            return best, best_start, best_end, best_endpoint, nonempty
        qual_point = (T <= TARGET) & (beta >= 0.0) & (beta <= 0.1)
        span_pt, start_pt, end_pt, endpt_pt, any_pt = longest(qual_point)
        boot = []
        for k in range(B):
            y = Tb[k]; bt = bb[k]; mask = (y <= TARGET) & (bt >= 0.0) & (bt <= 0.1)
            lc = _cross_up(y, TARGET, logn)
            b01 = _cross_down(bt, 0.1, logn)
            b0 = _cross_down(bt, 0.0, logn)
            span, st, en, ep, anyv = longest(mask)
            boot.append(dict(level_cross=lc, beta01_cross=b01, beta0_cross=b0,
                             span=span, start=st, end=en, endpoint=bool(ep), nonempty=bool(anyv),
                             endpoint_beta=float(bt[-1]), endpoint_level=bool(y[-1] <= TARGET)))
        bdf = pd.DataFrame(boot)
        def q(v):
            v = np.asarray(v, float); v = v[np.isfinite(v)]
            return (float(np.percentile(v, 2.5)) if len(v) else np.nan,
                    float(np.median(v)) if len(v) else np.nan,
                    float(np.percentile(v, 97.5)) if len(v) else np.nan)
        lc_q = q(bdf.level_cross); b01_q = q(bdf.beta01_cross); b0_q = q(bdf.beta0_cross)
        epb_q = q(bdf.endpoint_beta); sp_q = q(bdf.span); st_q = q(bdf.start); en_q = q(bdf.end)
        endpoint_ok = ((Tb[:, -1] <= TARGET) & (bb[:, -1] >= 0.0) & (bb[:, -1] <= 0.1))
        # Conservative pointwise 95%-band supported classification: entire bootstrap
        # band must be within level cap and [0,0.1] elasticity.
        beta_lo = np.percentile(bb, 2.5, axis=0); beta_hi = np.percentile(bb, 97.5, axis=0)
        T_hi = np.percentile(Tb, 97.5, axis=0)
        mask95 = (T_hi <= TARGET) & (beta_lo >= 0.0) & (beta_hi <= 0.1)
        sp95, st95, en95, en95p, any95 = longest(mask95)
        gkey = round(gamma, 6)
        rows.append(dict(scenario=name, alpha=alpha, gamma=gamma, replicates=int(arr["mean_total"].shape[1]), B=B,
            Nc_points=len(NCS),
            level_cross_point=_cross_up(T, TARGET, logn),
            level_cross_q025=lc_q[0], level_cross_median=lc_q[1], level_cross_q975=lc_q[2],
            level_cross_finite_fraction=float(np.isfinite(bdf.level_cross).mean()),
            level_always_below_point=bool(np.all(T <= TARGET)),
            level_cross_cal_lower=float(level_cal_lower) if np.isfinite(level_cal_lower) else np.nan,
            level_cross_cal_upper=float(level_cal_upper) if np.isfinite(level_cal_upper) else np.nan,
            level_cross_sim_z=zsim,
            beta01_cross_point=_cross_down(beta, 0.1, logn),
            beta01_cross_q025=b01_q[0], beta01_cross_median=b01_q[1], beta01_cross_q975=b01_q[2],
            beta01_finite_fraction=float(np.isfinite(bdf.beta01_cross).mean()),
            beta0_cross_point=_cross_down(beta, 0.0, logn),
            beta0_cross_q025=b0_q[0], beta0_cross_median=b0_q[1], beta0_cross_q975=b0_q[2],
            beta0_finite_fraction=float(np.isfinite(bdf.beta0_cross).mean()),
            endpoint_beta_point=float(beta[-1]), endpoint_beta_q025=epb_q[0],
            endpoint_beta_median=epb_q[1], endpoint_beta_q975=epb_q[2],
            endpoint_level_ok_fraction=float(bdf.endpoint_level.mean()),
            endpoint_qual_prob=float(endpoint_ok.mean()),
            selected_longest_ends_at_endpoint_fraction=float(bdf.endpoint.mean()),
            endpoint_beta_nonneg_fraction=float((bb[:, -1] >= 0.0).mean()),
            nonempty_prob=float(bdf.nonempty.mean()),
            longest_span_point=float(span_pt),
            longest_span_q025=sp_q[0], longest_span_median=sp_q[1], longest_span_q975=sp_q[2],
            longest_span_max=float(bdf.span.max()),
            point_start_log10Nc=float(start_pt) if np.isfinite(start_pt) else np.nan,
            point_end_log10Nc=float(end_pt) if np.isfinite(end_pt) else np.nan,
            start_log10Nc_q025=st_q[0], start_log10Nc_median=st_q[1], start_log10Nc_q975=st_q[2],
            end_log10Nc_q025=en_q[0], end_log10Nc_median=en_q[1], end_log10Nc_q975=en_q[2],
            supported95_n_points=int(mask95.sum()),
            supported95_span=float(sp95), supported95_endpoint=bool(mask95[-1]),
            supported95_start_log10Nc=float(st95) if np.isfinite(st95) else np.nan,
            supported95_end_log10Nc=float(en95) if np.isfinite(en95) else np.nan,
            reduced_longest_span_provisional=red_ranges.get(gkey, np.nan),
            scope="full four-state MC bootstrap; point curves and 256 resamples; raw spans use coarse 5-point log elasticity and are noise-fragmented; supported95 uses full pointwise 95% bands"))
    rdf = pd.DataFrame(rows)
    rdf.to_csv(OUT / "stage5_range_uncertainty.tsv", sep="\t", index=False, float_format="%.12g")

    # Threshold bootstrap uncertainty across fixed gamma scenarios (R=64 threshold scan)
    tp_raw = pd.read_csv(OUT / "stage5_threshold_replicates.tsv", sep="\t")
    useg = [0.012, 0.013, 0.0132, 0.0134, 0.0135]
    curves = {}
    for j, g in enumerate(useg):
        name = f"a0_g{g:.4f}"
        _, ar = load_raw_matrix(OUT / "stage5_threshold_replicates.tsv", name)
        Tb = boot_curve(ar["mean_total"], B, 7100 + j)
        bb = log_beta(Tb)
        curves[g] = (Tb, bb)
    def boot_gamma_any():
        roots = []
        bcap = {}
        for g in useg:
            Tb, bb = curves[g]
            bcap[g] = np.array([_beta_at_cross(Tb[k], bb[k], TARGET, logn, "up") for k in range(B)])
        for k in range(B):
            xs = [g for g in useg if np.isfinite(bcap[g][k])]
            ys = [bcap[g][k] for g in xs]
            if len(xs) < 2: continue
            for i in range(len(xs) - 1):
                a = ys[i] - 0.1; b = ys[i + 1] - 0.1
                if a == 0.0:
                    roots.append(xs[i]); break
                if a * b < 0:
                    roots.append(xs[i] + (xs[i + 1] - xs[i]) * (-a) / (b - a)); break
        return np.array(roots)
    ga_roots = boot_gamma_any()
    # endpoint bootstrap root across threshold scan gammas 0.0132..0.0136
    useend = [0.0132, 0.0134, 0.0135, 0.0136]
    endT = {}
    for j, g in enumerate(useend):
        name = f"a0_g{g:.4f}"
        _, ar = load_raw_matrix(OUT / "stage5_threshold_replicates.tsv", name)
        Tb = boot_curve(ar["mean_total"], B, 7200 + j)
        endT[g] = Tb[:, -1]
    eroots = []
    for k in range(B):
        xs = np.array(useend); ys = np.array([endT[g][k] for g in useend])
        # linear least squares T = a + b*gamma; root (TARGET-a)/b
        X = np.vstack([np.ones(len(xs)), xs]).T
        coef = np.linalg.lstsq(X, ys, rcond=None)[0]
        if abs(coef[1]) > 1e-15:
            eroots.append((TARGET - coef[0]) / coef[1])
    eroots = np.array(eroots)
    # corrected analytic weighted fit and derivative sign
    dh = pd.read_csv(OUT / "stage5_threshold_predictions.tsv", sep="\t")
    dh = dh[(dh.Nc > 9e12) & (dh.alpha == 0)]
    sel = (dh.gamma >= 0.0132) & (dh.gamma <= 0.0136)
    garr = dh.gamma.to_numpy(); Tarr = dh.mean_total.to_numpy(); seh = dh.se_total.to_numpy()
    X = np.vstack([np.ones(sel.sum()), garr[sel]]).T
    W = 1.0 / seh[sel] ** 2
    cov = np.linalg.inv(X.T @ (W[:, None] * X))
    coef = cov @ (X.T @ (W * Tarr[sel]))
    a, b = coef; end_root = float((TARGET - a) / b)
    grad = np.array([-1.0 / b, -(TARGET - a) / b ** 2])
    end_se_corrected = float(math.sqrt(grad @ cov @ grad))
    lev = level_threshold_validation()
    th_json = dict(
        gamma_any_reduced=float(root_global["gamma_any_min"]),
        gamma_any_mc_bootstrap_median=float(np.median(ga_roots)) if len(ga_roots) else None,
        gamma_any_mc_bootstrap_q025=float(np.percentile(ga_roots, 2.5)) if len(ga_roots) else None,
        gamma_any_mc_bootstrap_q975=float(np.percentile(ga_roots, 97.5)) if len(ga_roots) else None,
        gamma_any_bootstrap_fraction=float(len(ga_roots) / B),
        gamma_endpoint_reduced=float(root_global["gamma_endpoint_min"]),
        gamma_endpoint_mc_bootstrap_median=float(np.median(eroots)) if len(eroots) else None,
        gamma_endpoint_mc_bootstrap_q025=float(np.percentile(eroots, 2.5)) if len(eroots) else None,
        gamma_endpoint_mc_bootstrap_q975=float(np.percentile(eroots, 97.5)) if len(eroots) else None,
        gamma_endpoint_analytic_weighted_root=end_root,
        gamma_endpoint_analytic_weighted_se=end_se_corrected,
        gradient_used="[-(1/b), -((TARGET-a)/b^2)]",
        level_only_threshold=lev,
        simultaneous_endpoint_qualification="full-model endpoint qualification requires both T<=0.01643 and 0<=beta<=0.1; beta sign near endpoint is not statistically resolved by R256 MC, so no supported simultaneous endpoint threshold is claimed; reduced p=1 model predicts beta tiny positive and same root as level-only",
        note="level-only endpoint threshold uses T(endpoint)=0.01643; rescaling systematic shift 1.03e-6 separated from analytic fit SE 5.65e-7; gamma_any MC bootstrap includes elasticity-crossing noise")
    (OUT / "stage5_threshold_uncertainty.json").write_text(json.dumps(th_json, indent=2) + "\n")
    return rdf, th_json


def large_limits():
    rows = []
    for sc, a, g, dlt in [("neutral", 0.0, 0.0, 0.0),
                          ("ws_only", 0.0, 0.0, m.DELTA),
                          ("single_W_ref", m.DELTA, 0.0, m.DELTA),
                          ("single_S_ref", 0.0, m.DELTA, m.DELTA),
                          ("dual_ref", m.DELTA, m.DELTA, m.DELTA),
                          ("threshold_gamma_any", 0.0, 0.013090296, m.DELTA),
                          ("threshold_gamma_endpoint", 0.0, 0.013509870, m.DELTA),
                          ("weak_gamma_001", 0.0, 0.001, m.DELTA),
                          ("strong_gamma_05", 0.0, 0.05, m.DELTA)]:
        det = m.deterministic_fixed_point(a, g, delta=dlt)
        rows.append(dict(scenario=sc, alpha=a, gamma=g, delta=dlt,
            p=det["p"], v=det["v"], u_W=det["u_W"], H=det["H"],
            QW=det["QW"], QS=det["QS"], Q=det["Q"], total=det["total"],
            residual=det["residual"], converged=det["converged"],
            classification=("ordinary_neutral_saturation" if sc == "neutral" else
                            ("ordinary_W_S_only_mutation_saturation" if sc == "ws_only" else
                             ("no_within_S_suppression_at_high_census" if sc == "single_W_ref" else
                              ("low_mutation_selection_balance_ceiling" if g > 0 else "other"))))))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stage5_large_M_limits.tsv", sep="\t", index=False, float_format="%.12g")
    return df


def main():
    pred = process_primary()
    rec = control_recovery(pred)
    ori = orientation_table(pred)
    roots = threshold_roots()
    exactdf = exact1d_table()
    region = preference_region(roots)
    ranges = range_table(exactdf)
    scan = region_scan_summary(roots)
    lim = large_limits()
    anchor = anchor_separation()
    der_unc = derivative_range_validation()
    range_unc, th_unc = range_uncertainty(roots)
    sup95all = supported95_all_scenarios()
    ccal = crossing_calibration(range_unc)
    fine95 = supported95_finegrid()
    lvl_cal = level_duration_calibration(range_unc, ccal)
    end_cal = endpoint_threshold_calibration()
    th_unc["endpoint_calibration"] = end_cal
    (OUT / "stage5_threshold_uncertainty.json").write_text(json.dumps(th_unc, indent=2) + "\n")
    metrics = {
        "stage": 5, "run": "d-20261227T124609-d028f4ff", "base_commit": "bb827f8",
        "status": "within_class_discrimination_model_bounded_region",
        "model": {
            "alleles": ["A", "T", "G", "C"], "W": ["A", "T"], "S": ["G", "C"],
            "copying": "ordered donor/recipient q(a,r)=1/2+b_ar; antisymmetric b_ra=-b_ar; |b|<=1/2; b[S,W]=+0.178; b[A,T]=b_AT=alpha; b[G,C]=b_GC=gamma",
            "event_map": "M_i=x_i(1+2(Bx)_i); g=(1-U)x+U M; JC mutation mu/3 to each other base; WF sampling M=0.2Nc",
            "budget": {"U": m.U, "mu": m.MU, "delta": m.DELTA, "Ne_over_Nc": m.NE_OVER_NC,
                       "M_over_Nc": 0.2},
            "admissible_region": "max(|alpha|,|gamma|)<=0.5 for product pairs within classes; cross-class fixed 0.178; physical probability q in [0,1]",
            "exact_separation": "class p and H=2E[p(1-p)] are autonomous and independent of alpha,gamma; Q generator LQ separates alpha/gamma within-class terms and 2delta cross-class term",
            "symmetries": "Q invariant under alpha->-alpha (A<->T), gamma->-gamma (G<->C), and joint reverse-complement orientation; event-wise orientation average sets alpha=gamma=0, while persistent opposite-sign site preferences preserve Q and require average within-site diversity, not pooled frequencies",
            "large_pop": "deterministic fixed point solves p independently; within-S v and within-W u satisfy separate 1D mutation-selection equations",
        },
        "primary_scenarios": {sc: {"alpha": float(pred[pred.scenario == sc].alpha.iloc[0]),
                                   "gamma": float(pred[pred.scenario == sc].gamma.iloc[0]),
                                   "delta": float(pred[pred.scenario == sc].delta.iloc[0])}
                              for sc in pred.scenario.unique()},
        "recovery": {
            "neutral_max_abs_rel_total": float(rec[(rec.scenario == "neutral") & (rec.component == "pi_total")].rel_err.abs().max()),
            "ws_only_max_abs_rel_total": float(rec[(rec.scenario == "ws_only") & (rec.component == "pi_total")].rel_err.abs().max()),
            "neutral_max_abs_z_total": float(rec[(rec.scenario == "neutral") & (rec.component == "pi_total")].z.abs().max()),
            "ws_only_max_abs_z_total": float(rec[(rec.scenario == "ws_only") & (rec.component == "pi_total")].z.abs().max()),
        },
        "orientation": {
            "dual_vs_dual_negative_max_abs_z": float((ori.sign_symmetry_diff.abs() / np.maximum(ori.sign_symmetry_se, 1e-300)).max()),
            "dual_vs_dual_negative_mean_diff": float(ori.sign_symmetry_diff.mean()),
            "high_Nc1e13_within_site_total": float(ori.iloc[-1].total_within_site_average),
            "high_Nc1e13_eventwise_total": float(ori.iloc[-1].total_eventwise_orientation_average),
            "high_Nc1e13_pooled_frequency_total": float(ori.iloc[-1].total_pooled_frequency_diversity),
            "high_Nc1e13_within_site_minus_pooled": float(ori.iloc[-1].within_site_minus_pooled),
            "note": "persistent opposite-sign equal mixture: average within-site diversity is Q(|b|); event-wise orientation average is W/S-only; pooled allele frequencies overestimate diversity",
        },
        "thresholds": roots,
        "threshold_scope": "reduced p=1 S-class exact diffusion plus exact autonomous class H; full-model MC validation and finite-p corrections assessed separately; benchmark-only attempts separated from stronger conditional anchors",
        "threshold_uncertainty": th_unc,
        "range_uncertainty": range_unc.replace([np.inf, -np.inf], np.nan).where(pd.notnull(range_unc), None).to_dict(orient="records"),
        "derivative_validation": der_unc.to_dict(orient="records"),
        "supported95_all": sup95all.to_dict(orient="records"),
        "supported95_finegrid": fine95.to_dict(orient="records"),
        "level_duration_calibration": {"true_start": lvl_cal["true_start"], "true_end": lvl_cal["true_end"],
            "true_span": lvl_cal["true_span"], "z_sim": lvl_cal["z_sim"], "level_bounds": lvl_cal["level_bounds"],
            "duration_upper": lvl_cal["duration_upper"], "level_coverage": lvl_cal["level_coverage"],
            "duration_coverage": lvl_cal["duration_coverage"], "experiments": lvl_cal["E"],
            "table": lvl_cal["table"].to_dict(orient="records")},
        "endpoint_calibration": end_cal,
        "crossing_calibration": ccal.replace([np.inf, -np.inf], np.nan).where(pd.notnull(ccal), None).to_dict(orient="records"),
        "conditional_anchor": {
            "definition": "auxiliary Stage-4-style profile starting at matched W/S-only Nc=1e4 diversity, log-slope<=0.1, never above matched W/S-only baseline or cap",
            "Nc1e6_anchor_target": float(anchor[np.isclose(anchor.Nc,1e6)].iloc[0].anchor_target),
            "Nc1e6_H_exact": float(anchor[np.isclose(anchor.Nc,1e6)].iloc[0].H_exact),
            "Nc1e6_feasible_within_class": bool(anchor[np.isclose(anchor.Nc,1e6)].iloc[0].anchor_feasible_within_class),
            "n_infeasible_points": int((~anchor.anchor_feasible_within_class).sum()),
            "first_infeasible_Nc": float(anchor.loc[~anchor.anchor_feasible_within_class,"Nc"].iloc[0]) if (~anchor.anchor_feasible_within_class).any() else None,
            "note": "conditional anchor is stronger than benchmark-only and is impossible for within-class bias at points where target<H_exact; benchmark-only results use only pi_total<=0.01643 and elasticity band"
        },
        "qualifying_ranges": ranges.replace([np.inf, -np.inf], np.nan).where(pd.notnull(ranges), None).to_dict(orient="records"),
        "large_M_limits": lim.to_dict(orient="records"),
        "region_scan_rows": int(len(scan)),
        "threshold_scan": scan.to_dict(orient="records"),
    }
    def san(o):
        if isinstance(o, dict): return {k: san(v) for k, v in o.items()}
        if isinstance(o, (list, tuple, np.ndarray, pd.Series)): return [san(v) for v in o]
        if isinstance(o, (np.floating, float)) and not math.isfinite(float(o)): return None
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        return o
    lvl_cal["table"].to_csv(OUT / "stage5_uncertainty_calibration.tsv", sep="\t", index=False, float_format="%.12g")
    (OUT / "stage5_metrics.json").write_text(json.dumps(san(metrics), indent=2) + "\n")
    print(json.dumps(san({k: v for k, v in metrics.items() if k not in ("qualifying_ranges", "threshold_scan", "region_scan_rows")}), indent=2)[:4000])


if __name__ == "__main__":
    main()
