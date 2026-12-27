#!/usr/bin/env python3
"""Independent checks for the Stage 1 genealogy-conditioned neutral reference."""
from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import exp1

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
                                                              representative_MC_both=mc_both)), indent=2))


if __name__ == "__main__":
    main()
