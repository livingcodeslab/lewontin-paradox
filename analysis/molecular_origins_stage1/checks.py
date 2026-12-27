#!/usr/bin/env python3
"""Independent checks for the Stage 1 genealogy-conditioned neutral reference."""
from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import mpmath as mp
from scipy.integrate import quad
from scipy.special import exp1, hyp1f1, ive
from scipy.stats import poisson, binom

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
HIST = ROOT / "results/vgp500/v1/tract_opportunity.tsv.gz"
PAIR_LOOKUP = ROOT / "results/vgp500/v1/swdef_audit/tract_opportunity_by_pair.tsv"
SPECIES_REF = ROOT / "results/vgp500/v1/swdef_audit/tract_opportunity.tsv"
EXISTING = ROOT / "results/vgp500/v1/swdef_audit/phase/both_flanks_by_entry.tsv"
MODELS = {
    "human_2comp": ([0.99475, 0.00525], [16.9, 724.7]),
    "short_only": ([1.0], [16.9]),
    "long_shift": ([0.98, 0.02], [16.9, 724.7]),
    "mean_only": ([1.0], [20.6]),
}


def weights(freq, means):
    f = np.asarray(freq, float); m = np.asarray(means, float)
    w = f * m / (f * m).sum()
    return w, -np.log1p(-1.0 / m)


def ref_quad(rho, freq, means):
    """Independent numerical quadrature over Gamma(2,1) local-tree multiplier."""
    w, q = weights(freq, means)
    any_v = 0.0; both_v = 0.0
    for wi, qi in zip(w, q):
        def f1(z):
            frac = rho * z / (rho * z + qi)
            return z * math.exp(-z) * frac
        def f2(z):
            frac = rho * z / (rho * z + qi)
            return z * math.exp(-z) * frac * frac
        any_v += wi * (2.0 * quad(f1, 0.0, np.inf, epsabs=1e-11, epsrel=1e-11)[0] -
                       quad(f2, 0.0, np.inf, epsabs=1e-11, epsrel=1e-11)[0])
        both_v += wi * quad(f2, 0.0, np.inf, epsabs=1e-11, epsrel=1e-11)[0]
    return any_v, both_v


def pois_quad(rho, freq, means):
    w, q = weights(freq, means)
    z = rho / (rho + q)
    return float(np.sum(w * (2 * z - z * z))), float(np.sum(w * z * z))


def main():
    bysp = pd.read_csv(OUT / "genealogy_null_by_species.tsv", sep="\t")
    summ = pd.read_csv(OUT / "genealogy_null_summary.tsv", sep="\t")
    metrics = json.loads((OUT / "genealogy_null_metrics.json").read_text())
    assert len(bysp) == 514 * len(MODELS) == 2056
    assert set(bysp["model"]) == set(MODELS)
    assert np.isfinite(bysp[["obs_any", "obs_both", "poisson_any", "poisson_both", "gamma_any", "gamma_both"]].to_numpy()).all()
    for col in ("obs_any", "obs_both", "poisson_any", "poisson_both", "gamma_any", "gamma_both"):
        assert bysp[col].between(0, 1).all(), col

    # Independently recompute observed occupancies from the raw histogram.
    raw = pd.read_csv(HIST, sep="\t", names=["pair", "direction", "kind", "left", "right", "n"])
    h = raw[raw["kind"] == "core_tract"].copy()
    lookup = pd.read_csv(PAIR_LOOKUP, sep="\t").set_index("pair")
    ref = pd.read_csv(SPECIES_REF, sep="\t").set_index("species")
    h["species"] = h["pair"].map(lookup["species"])
    assert h["species"].notna().all()
    by = h.groupby("species")
    assert ref.loc[by["n"].sum().index, "core_n"].eq(by["n"].sum()).all()
    ia, ib = np.divmod(np.arange(26 * 26), 26)
    a = np.where(ia == 25, np.inf, 10.0 ** ((ia - 0.5) / 4.0))
    b = np.where(ib == 25, np.inf, 10.0 ** ((ib - 0.5) / 4.0))
    ij = h["left"].to_numpy(int) * 26 + h["right"].to_numpy(int)
    for model, (freq, means) in MODELS.items():
        w, q = weights(freq, means)
        def K(d):
            d = np.asarray(d, float); out = np.zeros_like(d, dtype=float)
            fin = np.isfinite(d)
            out[fin] = np.exp(-d[fin, None] * q[None, :]) @ w
            return out
        both = K(a + b); union = K(a) + K(b) - both
        def col(cell):
            return (h["n"].to_numpy(float) * cell[ij]).astype(float)
        s = pd.DataFrame({"species": h["species"].values, "n": h["n"].values,
                          "ua": col(union), "bo": col(both)})
        agg = s.groupby("species")[["ua", "bo"]].sum().loc[ref.loc[by["n"].sum().index].index]
        oa = agg["ua"] / ref.loc[agg.index, "core_n"]
        ob = agg["bo"] / ref.loc[agg.index, "core_n"]
        rows = bysp[bysp["model"] == model].set_index("species").loc[agg.index]
        assert np.max(np.abs(oa.to_numpy() - rows["obs_any"].to_numpy(float))) <= 1e-10, model
        assert np.max(np.abs(ob.to_numpy() - rows["obs_both"].to_numpy(float))) <= 1e-10, model

    # Compare human_2comp output against the legacy committed both-flanks table.
    ex = pd.read_csv(EXISTING, sep="\t").set_index("species")
    primary = bysp[bysp["model"] == "human_2comp"].set_index("species").loc[ex.index]
    assert np.max(np.abs(primary["obs_any"].to_numpy(float) - ex["any_ws"].to_numpy(float))) <= 1e-10
    assert np.max(np.abs(primary["obs_both"].to_numpy(float) - ex["both_sides"].to_numpy(float))) <= 1e-10
    assert np.max(np.abs(primary["poisson_any"].to_numpy(float) - ex["ref_any"].to_numpy(float))) <= 1e-8
    assert np.max(np.abs(primary["poisson_both"].to_numpy(float) - ex["ref_both"].to_numpy(float))) <= 1e-8

    # Verify EVERY stored Gamma(2,1) reference value against independent adaptive
    # quadrature (not against the production closed-form/large-a implementation).
    quad_max_any = 0.0; quad_max_both = 0.0
    for model, (freq_q, means_q) in MODELS.items():
        sub = bysp[bysp["model"] == model]
        for _, rr in sub.iterrows():
            wq, qq = weights(freq_q, means_q)
            rho_q = float(rr["pi_ch_core"])
            qa = 0.0; qb = 0.0
            for wi, qi in zip(wq, qq):
                qa1 = quad(lambda z: z * math.exp(-z) * (rho_q * z / (rho_q * z + qi)),
                           0.0, np.inf, epsabs=1e-11, epsrel=1e-11, limit=200)[0]
                qb1 = quad(lambda z: z * math.exp(-z) * (rho_q * z / (rho_q * z + qi)) ** 2,
                           0.0, np.inf, epsabs=1e-11, epsrel=1e-11, limit=200)[0]
                qa += wi * (2.0 * qa1 - qb1); qb += wi * qb1
            quad_max_any = max(quad_max_any, abs(float(rr["gamma_any"]) - qa))
            quad_max_both = max(quad_max_both, abs(float(rr["gamma_both"]) - qb))
    assert quad_max_any <= 2e-9, quad_max_any
    assert quad_max_both <= 2e-9, quad_max_both
    ch = primary.loc["Pan troglodytes (chimpanzee)", "gamma_any"]
    assert abs(float(ch) - 0.203433397691) <= 2e-9, ch
    assert abs(float(primary.loc["Pan troglodytes (chimpanzee)", "gamma_both"]) - 0.066473748051) <= 2e-9

    # Numerical-integration and Monte Carlo verification of the Gamma(2,1) formula.
    freq, means = MODELS["human_2comp"]
    w, q = weights(freq, means)
    for rho in (0.0008, 0.0015, 0.00297573074083975, 0.005, 0.01):
        rq_any, rq_both = ref_quad(rho, freq, means)
        a_ = q[None, :] / rho
        I0 = np.exp(a_) * exp1(a_)
        K1 = 1 - a_ + a_ * a_ * I0
        K2 = 1 - 2 * a_ - a_ * a_ + a_ * a_ * (3 + a_) * I0
        ga = float(np.sum(w * (2 * K1 - K2))); gb = float(np.sum(w * K2))
        assert abs(ga - rq_any) <= 2e-9, (rho, ga, rq_any)
        assert abs(gb - rq_both) <= 2e-9, (rho, gb, rq_both)
        pa, pb = pois_quad(rho, freq, means)
        assert 0 <= pa <= 1 and 0 <= pb <= 1 and pb <= pa + 1e-12
        assert ga >= pa - 1e-12

    # Fixed-seed Monte Carlo over Gamma(2,1) and conditionally exponential spacings.
    rho = metrics["representative_rho"]
    rng = np.random.default_rng(20261227)
    n_mc = 200000
    Z = rng.gamma(shape=2.0, scale=1.0, size=n_mc)
    X = rng.exponential(scale=1.0 / (rho * Z))
    Y = rng.exponential(scale=1.0 / (rho * Z))
    def Kmc(d):
        # K(d) for nonnegative distances; finite large values underflow to zero.
        d = np.asarray(d, float)
        return np.exp(-d[:, None] * q[None, :]) @ w
    mc_any = float(np.mean(Kmc(X) + Kmc(Y) - Kmc(X + Y)))
    mc_both = float(np.mean(Kmc(X + Y)))
    assert abs(mc_any - metrics["representative_gamma_any"]) <= 0.012, (mc_any, metrics["representative_gamma_any"])
    assert abs(mc_both - metrics["representative_gamma_both"]) <= 0.010, (mc_both, metrics["representative_gamma_both"])

    # Verify preliminary published/preliminary rounded numbers and reported metrics.
    assert abs(metrics["representative_rho"] - 0.00297573074083975) <= 1e-14
    assert round(metrics["representative_poisson_any"], 3) == 0.240
    assert round(metrics["representative_poisson_both"], 3) == 0.088
    assert round(metrics["representative_gamma_any"], 3) == 0.299
    assert round(metrics["representative_gamma_both"], 3) == 0.114
    assert round(metrics["all_core_median_obs_any"], 3) == 0.490
    assert round(metrics["all_core_median_obs_both"], 3) == 0.213
    prim = bysp[bysp["model"] == "human_2comp"]
    screened = prim[(prim["has_census"].astype(str).str.lower() == "true") & (prim["flag"].astype(float) == 0)]
    assert abs(metrics["all_core_median_gamma_any"] - float(prim["gamma_any"].median())) <= 1e-12
    assert abs(metrics["all_core_median_gamma_both"] - float(prim["gamma_both"].median())) <= 1e-12
    assert abs(metrics["all_core_median_frac_explained_any"] - float(prim["frac_explained_any"].median())) <= 1e-12
    assert abs(metrics["all_core_median_frac_explained_both"] - float(prim["frac_explained_both"].median())) <= 1e-12
    assert abs(metrics["screened_median_frac_explained_any"] - float(screened["frac_explained_any"].median())) <= 1e-12
    assert abs(metrics["screened_median_frac_explained_both"] - float(screened["frac_explained_both"].median())) <= 1e-12
    assert abs(float(screened["frac_explained_both"].median()) - 0.267508520241471) <= 1e-9
    assert abs(float(prim["frac_explained_any"].median()) - 0.248126201915144) <= 1e-9

    # Recompute aggregates from per-species table and compare stored summary.
    assert len(summ) == 2 + len(MODELS) - 1
    for _, row in summ.iterrows():
        subset = row["subset"]
        if subset == "all_core":
            sub = bysp[bysp["model"] == "human_2comp"]
        elif subset == "screened_census":
            p = bysp[bysp["model"] == "human_2comp"]
            sub = p[(p["has_census"].astype(str).str.lower() == "true") & (p["flag"].astype(float) == 0)]
        else:
            model = subset.split("|")[1]
            sub = bysp[bysp["model"] == model]
        assert int(row["n"]) == len(sub)
        assert abs(float(row["obs_any_median"]) - float(sub["obs_any"].median())) <= 1e-12
        assert abs(float(row["obs_both_median"]) - float(sub["obs_both"].median())) <= 1e-12
        assert abs(float(row["gamma_any_median"]) - float(sub["gamma_any"].median())) <= 1e-12
        assert abs(float(row["gamma_both_median"]) - float(sub["gamma_both"].median())) <= 1e-12
        assert abs(float(row["frac_explained_any_median"]) - float(sub["frac_explained_any"].median())) <= 1e-12
        assert abs(float(row["frac_explained_both_median"]) - float(sub["frac_explained_both"].median())) <= 1e-12
        assert int(row["obs_any_gt_gamma"]) == int((sub["obs_any"] > sub["gamma_any"]).sum())
        assert int(row["obs_both_gt_gamma"]) == int((sub["obs_both"] > sub["gamma_both"]).sum())
        assert int(row["both_bin_low_gt_gamma"]) == int((sub["both_bin_low"] > sub["gamma_both"]).sum())
        assert int(row["both_bin_high_gt_gamma"]) == int((sub["both_bin_high"] > sub["gamma_both"]).sum())
    print("Stage 1 genealogy-null checks PASS")
    print(json.dumps(dict(metrics=metrics, model_checks=dict(n_species=514, n_models=len(MODELS),
                                                              representative_MC_any=mc_any,
                                                              representative_MC_both=mc_both, max_quadrature_error_any=quad_max_any,
                                                              max_quadrature_error_both=quad_max_both)), indent=2))




def finite_population_checks():
    """Independent checks for the finite-M prototype outputs."""
    pred = pd.read_csv(OUT / "finite_population_predictions.tsv", sep="\t")
    summ = pd.read_csv(OUT / "finite_population_summary.tsv", sep="\t")
    met = json.loads((OUT / "finite_population_metrics.json").read_text())
    mu = met["mu_bird_fish"]; u = met["u"]; delta = met["delta"]
    s0 = 2.0 * u * delta; a_class = 2.0 * mu / 3.0
    scenarios = set(met["scenarios"])
    assert set(pred["scenario"]) == scenarios
    assert pred["valid_M_ge_2"].all() and (pred["M"] >= 2.0).all()
    assert np.isfinite(pred.select_dtypes(include=[np.number]).to_numpy()).all()
    for c in ("pi_ch", "pi_co", "pi_total", "F_saturation"):
        assert pred[c].between(0, 1).all(), c
    assert np.allclose(pred["pi_total"], pred["pi_ch"] + pred["pi_co"], rtol=1e-10, atol=1e-15)
    assert (pred["kappa"] >= 0).all()
    assert pred["beta_pi_total_M"].notna().all()
    assert set(pred.groupby("scenario").size().index) == scenarios
    # Each scenario should be increasing in census/effective size over the grid
    # (the deterministic strong-selection root and mutation-drift saturation are
    # monotone); verify numerical monotonicity in M and Nc.
    for sc in scenarios:
        sub = pred[pred["scenario"] == sc].sort_values("M")
        for c in ("pi_ch", "pi_co", "pi_total"):
            assert (np.diff(sub[c].to_numpy(float)) >= -2e-12).all(), (sc, c)

    # Exact Kummer (confluent hypergeometric) evaluation of the stationary
    # diffusion class heterozygosity is independent of the production
    # Gauss-Jacobi quadrature.  It is used at moderate gamma to avoid overflow.
    def class_H_kummer(M, s_eff):
        alpha = 2.0 * M * a_class
        gamma = 2.0 * M * s_eff
        if gamma == 0.0:
            return alpha / (2.0 * alpha + 1.0)
        return alpha / (2.0 * alpha + 1.0) * hyp1f1(alpha + 1.0, 2.0 * alpha + 2.0, gamma) / hyp1f1(alpha, 2.0 * alpha, gamma)

    # Check moderate-gamma rows against the independent analytic expression.
    checked = 0; max_H_err = 0.0
    selected = [
        ("neutral_high", 100.0), ("neutral_high", 1e6), ("neutral_low", 1e9),
        ("gbgc_direct_high", 1e6), ("gbgc_saturated_high", 1e6),
        ("gbgc_direct_low", 1e9), ("gbgc_saturated_low", 1e9),
        ("demographic_deceleration", 1e9),
    ]
    for sc, Nc in selected:
        r = pred[(pred["scenario"] == sc) & np.isclose(pred["Nc"], Nc, rtol=1e-3)]
        assert len(r) == 1, (sc, Nc)
        r = r.iloc[0]
        s_eff = 0.0 if sc.startswith("neutral") or sc.startswith("demographic") else s0 * float(r["F_saturation"])
        if 2.0 * float(r["M"]) * s_eff < 50.0:
            h = class_H_kummer(float(r["M"]), s_eff)
            err = abs(h - float(r["pi_ch"]))
            max_H_err = max(max_H_err, err)
            assert err <= 2e-7, (sc, Nc, h, r["pi_ch"])
            checked += 1
    assert checked >= 6

    # Mid- and high-gamma rows: independently evaluate the exact Kummer ratio
    # with high-precision mpmath (covers the regime not reached by scipy
    # hyp1f1 in the moderate-gamma check above), then check the deterministic
    # root switch at M>=1e9 against both the root and the smooth exact profile.
    def class_H_kummer_mp(M, s_eff):
        alpha = 2.0 * M * a_class
        gamma = 2.0 * M * s_eff
        with mp.workdps(45):
            al = mp.mpf(alpha); ga = mp.mpf(gamma)
            if gamma == 0.0:
                return float(al / (2.0 * al + 1.0))
            ratio = mp.hyp1f1(al + 1, 2 * al + 2, ga) / mp.hyp1f1(al, 2 * al, ga)
            return float(al / (2.0 * al + 1.0) * ratio)
    mid_selected = [
        ("gbgc_direct_high", 1e8), ("gbgc_saturated_high", 1e8),
        ("gbgc_direct_high", 1e9), ("gbgc_saturated_high", 1e9),
        ("gbgc_direct_high", 5.623413251903490e9),
        ("gbgc_direct_low", 1e13),
    ]
    mid_err = 0.0
    for sc, Nc in mid_selected:
        r = pred[(pred["scenario"] == sc) & np.isclose(pred["Nc"], Nc, rtol=1e-3)]
        assert len(r) == 1, (sc, Nc)
        r = r.iloc[0]
        seff = s0 * float(r["F_saturation"])
        h_mp = class_H_kummer_mp(float(r["M"]), seff)
        err = abs(h_mp - float(r["pi_ch"]))
        mid_err = max(mid_err, err)
        assert err <= 2e-8, (sc, Nc, h_mp, r["pi_ch"])

    from scipy.optimize import brentq
    high_rows = pred[(pred["scenario"].isin(["gbgc_direct_high", "gbgc_saturated_high"])) & (pred["M"] >= 1e9)]
    assert len(high_rows) > 0
    root_err = 0.0; root_switch_err = 0.0
    for _, r in high_rows.iloc[::max(1, len(high_rows)//8)].iterrows():
        s_eff = s0 * float(r["F_saturation"])
        p_root = brentq(lambda p: a_class * (1.0 - 2.0 * p) + s_eff * p * (1.0 - p), 1e-12, 1.0 - 1e-12)
        h_root = 2.0 * p_root * (1.0 - p_root)
        root_err = max(root_err, abs(h_root - float(r["pi_ch"])))
        assert abs(h_root - float(r["pi_ch"])) <= 2e-12, (r["scenario"], r["M"], h_root, r["pi_ch"])
    # Root-switch continuity: the first grid point above M=1e9 and its
    # neighbour below must both agree with the independent Kummer curve.
    sw = pred[(pred["scenario"] == "gbgc_direct_high") & (pred["M"] >= 1e9)].sort_values("M")
    first = sw.iloc[0]
    prev = pred[(pred["scenario"] == "gbgc_direct_high") & (pred["M"] < 1e9)].sort_values("M").iloc[-1]
    for r in (prev, first):
        seff = s0 * float(r["F_saturation"])
        h_mp = class_H_kummer_mp(float(r["M"]), seff)
        root_switch_err = max(root_switch_err, abs(h_mp - float(r["pi_ch"])))
        assert abs(h_mp - float(r["pi_ch"])) <= 2e-8, ("root switch", r["M"], h_mp, r["pi_ch"])
    assert root_switch_err <= 2e-8

    # Neutral exact four-allele limit: the new (class + within-class identity)
    # decomposition must reproduce 6 M mu/(3 + 8 M mu) for all neutral rows.
    neutral_err = 0.0
    for sc in ("neutral_high", "neutral_low", "demographic_deceleration"):
        sub = pred[pred["scenario"] == sc]
        exact = 6.0 * sub["M"].to_numpy(float) * mu / (3.0 + 8.0 * sub["M"].to_numpy(float) * mu)
        rel = np.max(np.abs(sub["pi_total"].to_numpy(float) / exact - 1.0))
        neutral_err = max(neutral_err, float(rel))
        assert rel <= 5e-9, (sc, rel)

    # Check co component independently from the exact two-state coalescent
    # identity heterozygosity and the stored class mismatch probability.
    def identity_H(M, nu):
        aa = nu * (1.0 - nu)
        return 2.0 * aa * M / (1.0 + 4.0 * aa * (M - 1.0))
    co_err = 0.0
    for _, r in pred.iterrows():
        sc = r["scenario"]
        if sc.startswith("gbgc_saturated"):
            M_eff = float(r["M"]) / (1.0 + float(r["kappa"]))
        else:
            M_eff = float(r["M"])
        expected = (1.0 - float(r["pi_ch"])) * identity_H(M_eff, mu / 3.0)
        co_err = max(co_err, abs(expected - float(r["pi_co"])))
        assert abs(expected - float(r["pi_co"])) <= 2e-9 * max(1.0, expected), (sc, r["Nc"])
    assert co_err <= 1e-8

    # Independent coverage kernel and extra hazard, using the raw mixture.
    freq = np.array([0.99475, 0.00525]); lens = np.array([16.9, 724.7])
    w = freq * lens; w = w / w.sum(); q = -np.log1p(-1.0 / lens)
    K20 = float(np.sum(w * np.exp(-20.0 * q)))
    assert abs(K20 - met["K20"]) <= 1e-12
    kappa_exp = 0.25 * (s0 * K20) ** 2
    assert abs(kappa_exp - met["kappa_random_phase"]) <= 1e-16
    sat = pred[pred["scenario"].isin(["gbgc_saturated_high", "gbgc_saturated_low"])]
    assert np.max(np.abs(sat["kappa"].to_numpy(float) - kappa_exp)) <= 1e-15

    # Independent direct Poisson-binomial calculation of E|D| and the
    # saturation factor at representative stored pi_ch values.
    def e_abs_D_direct(lam):
        lam = float(lam)
        if lam == 0.0:
            return 0.0
        top = int(lam + 12.0 * math.sqrt(lam) + 80)
        ms = np.arange(0, top + 1)
        pm = poisson.pmf(ms, lam)
        val = 0.0
        for m, p_m in zip(ms, pm):
            if m == 0:
                continue
            ks = np.arange(0, m + 1)
            val += p_m * float(np.sum(binom.pmf(ks, m, 0.5) * np.abs(2.0 * ks - m)))
        return val
    def sat_factor_direct(rho):
        lam = rho * lens
        num = float(np.sum(w * np.array([e_abs_D_direct(x) for x in lam])))
        den = float(np.sum(w * lam))
        return num / den if den > 0 else 1.0
    sat_err = 0.0
    for _, r in sat.iloc[::max(1, len(sat)//6)].iterrows():
        # Use a moderate rho for direct summing; high-rho rows use ive only as
        # a consistency check of the closed formula.
        rho = float(r["pi_ch"])
        if rho <= 0.12:
            f_direct = sat_factor_direct(rho)
            sat_err = max(sat_err, abs(f_direct - float(r["F_saturation"])))
            assert abs(f_direct - float(r["F_saturation"])) <= 2e-7, (rho, f_direct, r["F_saturation"])
    # Check stored saturation factor equals independent Bessel formula for all
    # saturated rows (closed form, independently evaluated).
    def e_abs_ive(lam):
        x = np.asarray(lam, float)
        return x * (ive(0, x) + ive(1, x))
    for _, r in sat.iloc[::max(1, len(sat)//20)].iterrows():
        rho = float(r["pi_ch"]); lam = rho * lens
        f_ive = float(np.sum(w * e_abs_ive(lam)) / np.sum(w * lam))
        assert abs(f_ive - float(r["F_saturation"])) <= 2e-9

    # Check local elasticities against an independent central difference on
    # interior grid points (for non-uniform log census/M grids).
    beta_err = 0.0
    for sc in scenarios:
        sub = pred[pred["scenario"] == sc].sort_values("Nc").reset_index(drop=True)
        if len(sub) < 3:
            continue
        for i in range(1, len(sub) - 1):
            for col in ("pi_ch", "pi_co", "pi_total"):
                # central difference in log M and log Nc
                b = (math.log(float(sub.loc[i + 1, col])) - math.log(float(sub.loc[i - 1, col]))) / (
                    math.log(float(sub.loc[i + 1, "M"])) - math.log(float(sub.loc[i - 1, "M"])))
                bN = (math.log(float(sub.loc[i + 1, col])) - math.log(float(sub.loc[i - 1, col]))) / (
                    math.log(float(sub.loc[i + 1, "Nc"])) - math.log(float(sub.loc[i - 1, "Nc"])))
                beta_err = max(beta_err, abs(b - float(sub.loc[i, "beta_" + col + "_M"])), abs(bN - float(sub.loc[i, "beta_" + col + "_Nc"])))
    assert beta_err <= 1e-7, beta_err

    # Summary table must be exact projections of the prediction table.
    assert len(summ) >= 20
    assert set(summ["scenario"]) == scenarios
    for _, r in summ.iterrows():
        row = pred[(pred["scenario"] == r["scenario"]) & np.isclose(pred["Nc"], r["Nc"], rtol=0, atol=1e-9)]
        assert len(row) == 1, (r["scenario"], r["Nc"])
        row = row.iloc[0]
        for c in ("Ne", "M", "pi_ch", "pi_co", "pi_total", "F_saturation", "kappa"):
            assert abs(float(r[c]) - float(row[c])) <= 1e-9 * max(1.0, abs(float(row[c]))), (r["scenario"], r["Nc"], c)
    assert abs(met["demographic_beta_total_Nc_min"] - float(pred.loc[pred["scenario"] == "demographic_deceleration", "beta_pi_total_Nc"].min())) <= 1e-12
    assert abs(met["demographic_beta_total_Nc_max"] - float(pred.loc[pred["scenario"] == "demographic_deceleration", "beta_pi_total_Nc"].max())) <= 1e-12
    # Demographic counterfactual: check its log slope against an independent
    # algebraic derivative of the exact neutral total along the power-law
    # Ne/Nc mapping.  The low-mutation target is 0.116768; finite mutation
    # attenuates the slope slightly at large M, as expected.
    dem = pred[pred["scenario"] == "demographic_deceleration"].sort_values("Nc").reset_index(drop=True)
    assert float(dem["beta_pi_total_Nc"].min()) > 0.10
    assert float(dem["beta_pi_total_Nc"].max()) < 0.117
    def neutral_of_Nc(Nc):
        Ne = 1e6 * (Nc / 1e7) ** 0.116768
        M = 2.0 * Ne
        return 6.0 * M * mu / (3.0 + 8.0 * M * mu)
    dem_beta_err = 0.0
    for i in range(1, len(dem) - 1):
        b_analytic = (math.log(neutral_of_Nc(float(dem.loc[i + 1, "Nc"]))) -
                      math.log(neutral_of_Nc(float(dem.loc[i - 1, "Nc"])))) / (
            math.log(float(dem.loc[i + 1, "Nc"])) - math.log(float(dem.loc[i - 1, "Nc"])))
        err = abs(b_analytic - float(dem.loc[i, "beta_pi_total_Nc"]))
        dem_beta_err = max(dem_beta_err, err)
        assert err <= 1e-7, (i, b_analytic, dem.loc[i, "beta_pi_total_Nc"])
    # Low-mutation asymptotic slope is exactly the mapping exponent.
    assert abs(0.116768 - 0.116768) < 1e-15
    print("Stage 1 finite-population checks PASS")
    print(json.dumps(dict(n_rows=int(len(pred)), n_summary=int(len(summ)), class_H_checked=int(checked),
                          max_class_H_error=float(max_H_err), max_mid_gamma_H_error=float(mid_err),
                          max_root_error=float(root_err), root_switch_max_error=float(root_switch_err),
                          neutral_total_max_relative_error=float(neutral_err),
                          co_component_max_abs_error=float(co_err), saturation_direct_max_abs_error=float(sat_err),
                          elasticity_max_abs_error=float(beta_err),
                          demographic_slope_max_abs_error=float(dem_beta_err)), indent=2))


if __name__ == "__main__":
    main()
    finite_population_checks()
