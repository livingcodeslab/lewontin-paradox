#!/usr/bin/env python3
"""Stage 1 independent genealogy-conditioned neutral reference for tract occupancy.

Reproduces the observed core-tract union/both-flank occupancy directly from the
raw joint nearest-neighbor histogram and evaluates two neutral references on
the same tract-length mixture:
  * homogeneous Poisson W/S positions with density rho = pi_ch_core;
  * shared neutral genealogy, where conditional on a focal SNP the local tree
    length ratio is Z ~ Gamma(shape=2, scale=1), so conditional W/S density is
    rho*Z and nearest distances are conditionally Exp(rho*Z).

No heuristic averaging over the tract model: K(d) = sum_i w_i exp(-q_i d)
is integrated exactly over Z, with q_i = -log(1 - 1/m_i).
"""
from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import exp1

ROOT = Path(__file__).resolve().parents[2]
HIST = ROOT / "results/vgp500/v1/tract_opportunity.tsv.gz"
PAIR_LOOKUP = ROOT / "results/vgp500/v1/swdef_audit/tract_opportunity_by_pair.tsv"
SPECIES_REF = ROOT / "results/vgp500/v1/swdef_audit/tract_opportunity.tsv"
EXISTING_BOTH = ROOT / "results/vgp500/v1/swdef_audit/phase/both_flanks_by_entry.tsv"
OUT = Path(__file__).resolve().parent

MODELS = {
    "human_2comp": ([0.99475, 0.00525], [16.9, 724.7]),
    "short_only": ([1.0], [16.9]),
    "long_shift": ([0.98, 0.02], [16.9, 724.7]),
    "mean_only": ([1.0], [20.6]),
}
NONE_BIN = 25


def exp_a_e1(a):
    """Stable evaluation of exp(a) * E1(a) for positive a."""
    a = np.asarray(a, float)
    out = np.empty_like(a)
    small = a < 700.0
    if np.any(small):
        out[small] = np.exp(a[small]) * exp1(a[small])
    large = ~small
    if np.any(large):
        # Asymptotic expansion E1(a) e^a ~ (1/a)(1 - 1/a + 2!/a^2 - ...).
        x = a[large]
        inv = 1.0 / x
        out[large] = inv * (1.0 - inv * (1.0 - inv * (2.0 - inv * (6.0 - inv * (24.0 - inv * 120.0)))))
    return out


def model_weights(freq, means):
    freq = np.asarray(freq, float)
    means = np.asarray(means, float)
    w = freq * means
    w = w / w.sum()
    q = -np.log1p(-1.0 / means)
    return w, q


def reference_by_rho(rho, model):
    """Return (poisson_any, poisson_both, gamma_any, gamma_both) for vector rho."""
    freq, means = MODELS[model]
    w, q = model_weights(freq, means)
    rho = np.asarray(rho, float)
    if np.any(rho <= 0):
        raise ValueError("rho must be positive")
    z = rho[:, None] / (rho[:, None] + q[None, :])
    p_any = (w[None, :] * (2.0 * z - z * z)).sum(axis=1)
    p_both = (w[None, :] * (z * z)).sum(axis=1)
    a = q[None, :] / rho[:, None]
    K1 = np.empty_like(a); K2 = np.empty_like(a)
    sm = a < 50.0
    if np.any(sm):
        I0 = exp_a_e1(a[sm])
        K1[sm] = 1.0 - a[sm] + a[sm] * a[sm] * I0
        K2[sm] = 1.0 - 2.0 * a[sm] - a[sm] * a[sm] + a[sm] * a[sm] * (3.0 + a[sm]) * I0
    lg = ~sm
    if np.any(lg):
        inv = 1.0 / a[lg]
        # Asymptotic expansions of E_Z[(Z/(Z+a))^k] for large a, Z~Gamma(2,1).
        K1[lg] = inv * (1.0 - inv * (2.0 - inv * (6.0 - inv * (24.0 - inv * (120.0 - inv * 720.0)))))
        K2[lg] = inv * inv * (2.0 - inv * (12.0 - inv * (72.0 - inv * (480.0 - inv * (3600.0 - inv * 30240.0)))))
    g_any = (w[None, :] * (2.0 * K1 - K2)).sum(axis=1)
    g_both = (w[None, :] * K2).sum(axis=1)
    return p_any, p_both, g_any, g_both


def kernel_values(dist, model):
    """K(d) for an array of distances (inf -> 0)."""
    freq, means = MODELS[model]
    w, q = model_weights(freq, means)
    d = np.asarray(dist, float)
    out = np.zeros_like(d, dtype=float)
    fin = np.isfinite(d)
    if np.any(fin):
        out[fin] = np.exp(-d[fin, None] * q[None, :]) @ w
    return out


def load_observed():
    raw = pd.read_csv(HIST, sep="\t", names=["pair", "direction", "kind", "left", "right", "n"])
    h = raw.loc[raw["kind"].eq("core_tract")].copy()
    sizes = raw.loc[raw["kind"].eq("core_con_sites")].set_index(["pair", "direction"])["left"]
    counts = h.groupby(["pair", "direction"])["n"].sum()
    assert counts.sort_index().equals(sizes[sizes.gt(0)].astype(counts.dtype).sort_index())
    lookup = pd.read_csv(PAIR_LOOKUP, sep="\t").set_index("pair")
    ref = pd.read_csv(SPECIES_REF, sep="\t").set_index("species")
    h["species"] = h["pair"].map(lookup["species"])
    assert h["species"].notna().all()
    assert h["left"].between(1, NONE_BIN).all() and h["right"].between(1, NONE_BIN).all()
    ij = h["left"].to_numpy(int) * 26 + h["right"].to_numpy(int)
    by = h.groupby("species")
    res = ref.loc[by["n"].sum().index].copy()
    assert res["core_n"].eq(by["n"].sum()).all()
    return h, ij, res


def observed_metrics(h, ij, res, model):
    ia, ib = np.divmod(np.arange(26 * 26), 26)
    def dist(i, midpoint=True):
        if midpoint:
            return np.where(i == NONE_BIN, np.inf, 10.0 ** ((i - 0.5) / 4.0))
        return np.where(i == NONE_BIN, np.inf, np.ceil(10.0 ** ((i - 1.0) / 4.0)))
    a, b = dist(ia), dist(ib)
    both = kernel_values(a + b, model)
    union = kernel_values(a, model) + kernel_values(b, model) - both
    def mean_col(cell):
        vals = h["n"].to_numpy(float) * cell[ij]
        return pd.Series(vals, index=h.index).groupby(h["species"]).sum() / res["core_n"]
    obs_any = mean_col(union); obs_both = mean_col(both)
    # Binning sensitivity for both sides
    def upper(i):
        return np.where(i >= 24, np.inf, np.ceil(10.0 ** (i / 4.0)) - 1.0)
    both_low = mean_col(kernel_values(upper(ia) + upper(ib), model))
    a2, b2 = dist(ia, False), dist(ib, False)
    both_high = mean_col(kernel_values(a2 + b2, model))
    return obs_any, obs_both, both_low, both_high


def summarise(df, mask, label):
    sub = df.loc[mask].copy()
    out = dict(subset=label, n=int(len(sub)),
               median_rho=float(sub["pi_ch_core"].median()),
               obs_any_median=float(sub["obs_any"].median()),
               obs_both_median=float(sub["obs_both"].median()),
               poisson_any_median=float(sub["poisson_any"].median()),
               poisson_both_median=float(sub["poisson_both"].median()),
               gamma_any_median=float(sub["gamma_any"].median()),
               gamma_both_median=float(sub["gamma_both"].median()),
               excess_any_median=float((sub["obs_any"] - sub["poisson_any"]).median()),
               excess_both_median=float((sub["obs_both"] - sub["poisson_both"]).median()),
               gamma_added_any_median=float((sub["gamma_any"] - sub["poisson_any"]).median()),
               gamma_added_both_median=float((sub["gamma_both"] - sub["poisson_both"]).median()),
               frac_explained_any_median=float(sub["frac_explained_any"].median()),
               frac_explained_both_median=float(sub["frac_explained_both"].median()),
               frac_explained_any_q25=float(sub["frac_explained_any"].quantile(.25)),
               frac_explained_any_q75=float(sub["frac_explained_any"].quantile(.75)),
               frac_explained_both_q25=float(sub["frac_explained_both"].quantile(.25)),
               frac_explained_both_q75=float(sub["frac_explained_both"].quantile(.75)),
               obs_any_gt_gamma=int((sub["obs_any"] > sub["gamma_any"]).sum()),
               obs_both_gt_gamma=int((sub["obs_both"] > sub["gamma_both"]).sum()),
               gamma_any_gt_poisson=int((sub["gamma_any"] > sub["poisson_any"]).sum()),
               gamma_both_gt_poisson=int((sub["gamma_both"] > sub["poisson_both"]).sum()),
               both_bin_low_gt_gamma=int((sub["both_bin_low"] > sub["gamma_both"]).sum()),
               both_bin_high_gt_gamma=int((sub["both_bin_high"] > sub["gamma_both"]).sum()))
    return out


def main():
    h, ij, res = load_observed()
    frames = []
    for model in MODELS:
        obs_any, obs_both, both_low, both_high = observed_metrics(h, ij, res, model)
        if model == "human_2comp" and EXISTING_BOTH.exists():
            ex = pd.read_csv(EXISTING_BOTH, sep="\t").set_index("species").loc[res.index]
            assert float(np.max(np.abs(obs_any.to_numpy() - ex["any_ws"].to_numpy(float)))) <= 1e-10
            assert float(np.max(np.abs(obs_both.to_numpy() - ex["both_sides"].to_numpy(float)))) <= 1e-10
        rho = res["pi_ch_core"].to_numpy(float)
        p_any, p_both, g_any, g_both = reference_by_rho(rho, model)
        tab = res[["clade", "flag", "has_census", "core_n", "pi_ch_core"]].copy()
        tab["model"] = model
        tab["obs_any"] = obs_any.to_numpy(float)
        tab["obs_both"] = obs_both.to_numpy(float)
        tab["poisson_any"] = p_any
        tab["poisson_both"] = p_both
        tab["gamma_any"] = g_any
        tab["gamma_both"] = g_both
        tab["both_bin_low"] = both_low.to_numpy(float)
        tab["both_bin_high"] = both_high.to_numpy(float)
        den_any = tab["obs_any"] - tab["poisson_any"]
        den_both = tab["obs_both"] - tab["poisson_both"]
        tab["frac_explained_any"] = (tab["gamma_any"] - tab["poisson_any"]) / den_any.where(den_any > 0, np.nan)
        tab["frac_explained_both"] = (tab["gamma_both"] - tab["poisson_both"]) / den_both.where(den_both > 0, np.nan)
        frames.append(tab.reset_index())
    all_df = pd.concat(frames, ignore_index=True)
    all_df.to_csv(OUT / "genealogy_null_by_species.tsv", sep="\t", index=False, float_format="%.12g")

    primary = all_df[all_df["model"] == "human_2comp"].copy()
    screened = (primary["has_census"].astype(str).str.lower() == "true") & (primary["flag"].astype(float) == 0)
    all_mask = np.ones(len(primary), dtype=bool)
    summaries = [summarise(primary, all_mask, "all_core"), summarise(primary, screened.to_numpy(), "screened_census")]
    for model in MODELS:
        if model != "human_2comp":
            mdf = all_df[all_df["model"] == model]
            summaries.append(summarise(mdf, np.ones(len(mdf), dtype=bool), f"all_core|{model}"))
    sm = pd.DataFrame(summaries)
    sm.to_csv(OUT / "genealogy_null_summary.tsv", sep="\t", index=False, float_format="%.12g")

    # Representative-density verification of the four published/preliminary medians
    rho_med = float(primary["pi_ch_core"].median())
    pa, pb, ga, gb = reference_by_rho(np.array([rho_med]), "human_2comp")
    metrics = dict(
        script="analysis/molecular_origins_stage1/genealogy_null.py",
        model="human_2comp",
        n_all_core=int(len(primary)),
        n_screened_census=int(screened.sum()),
        representative_rho=rho_med,
        representative_poisson_any=float(pa[0]),
        representative_poisson_both=float(pb[0]),
        representative_gamma_any=float(ga[0]),
        representative_gamma_both=float(gb[0]),
        all_core_median_obs_any=float(primary["obs_any"].median()),
        all_core_median_obs_both=float(primary["obs_both"].median()),
        all_core_median_poisson_any=float(primary["poisson_any"].median()),
        all_core_median_poisson_both=float(primary["poisson_both"].median()),
        all_core_median_gamma_any=float(primary["gamma_any"].median()),
        all_core_median_gamma_both=float(primary["gamma_both"].median()),
        all_core_median_frac_explained_any=float(primary["frac_explained_any"].median()),
        all_core_median_frac_explained_both=float(primary["frac_explained_both"].median()),
        screened_median_frac_explained_any=float(primary.loc[screened, "frac_explained_any"].median()),
        screened_median_frac_explained_both=float(primary.loc[screened, "frac_explained_both"].median()),
        existing_both_flanks_match=True,
        note="Gamma(2,1) local-genealogy neutral reference; exact integration over tract mixture; no recombination within tract or population-size variation yet.",
    )
    (OUT / "genealogy_null_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))
    print(sm.to_string(index=False))


if __name__ == "__main__":
    main()
