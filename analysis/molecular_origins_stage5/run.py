#!/usr/bin/env python3
"""Stage 5 analysis: primary controls, orientation, exact reduction, thresholds, region."""
from __future__ import annotations
import json, math
from pathlib import Path
from functools import lru_cache
import numpy as np, pandas as pd
from scipy.optimize import brentq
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
    (OUT / "stage5_metrics.json").write_text(json.dumps(san(metrics), indent=2) + "\n")
    print(json.dumps(san({k: v for k, v in metrics.items() if k not in ("qualifying_ranges", "threshold_scan", "region_scan_rows")}), indent=2)[:4000])


if __name__ == "__main__":
    main()
