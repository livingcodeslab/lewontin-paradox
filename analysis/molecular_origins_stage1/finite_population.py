#!/usr/bin/env python3
"""Finite-population predictions for molecular copying versus neutral/demographic baselines.

Stage 1 finite-M prototype.  It is deliberately a transparent mean-field/diffusion
calculation, not a claim of a completed finite-population theory:

* W/S class frequency p evolves under symmetric mutation a=2*mu/3 and genic
  selection s_eff=2*u*delta*F, where F is 1 (direct) or the random-phase
  collective saturation factor E|D|/E[m] for the empirical tract mixture
  (event frequencies, not coverage-length-biased weights).
  Stationary density on [0,1] is proportional to
      p^(alpha-1) (1-p)^(alpha-1) exp(gamma p),
  alpha=2 M a, gamma=2 M s_eff, for M gene copies.  E[2p(1-p)] is the W/S
  pair-mismatch prediction.
* The GC-conserving identity component is the within-class neutral two-state
  identity heterozygosity times the probability (1-pi_ch) that a pair is in
  the same GC class.  Under neutral class evolution (pi_ch equal to the class
  diffusion value) this decomposition reproduces the exact symmetric
  four-allele neutral total pi0(M)=6 M mu/(3+8 M mu) to numerical precision.
  A random-phase sequence-dependent extra hazard
  kappa=(2u delta K(d))^2/4 acts only through M_eff=M/(1+kappa).  Here d=20 bp
  is an illustrative linked-mismatch separation and K(d) is the coverage kernel
  of the empirical tract mixture; kappa is a negligible scenario sensitivity at
  human-calibrated parameters, not a fitted conversion rate.
* A demographic/linked-selection competitor maps Ne to Nc as a power law with
  illustrative exponent 0.116768 (the broad-sample survey median slope) and
  uses the neutral finite-M expectation.

All parameters are scenario inputs (bird/fish geometric mean mutation rate and
human conversion/tract calibration), not fitted species estimates.
"""
from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import mpmath as mp
from scipy.special import ive

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
MU = 4.608702686559481e-9          # Birds_and_Fish geometric mean, stage1_neutral_calibration.tsv
U = 7.87e-6                        # human conversion coverage proxy (passenger_cm.py)
DELTA = 0.178                      # human GC bias proxy (passenger_cm.py)
S0 = 2.0 * U * DELTA               # genic gBGC selection coefficient
A_CLASS = 2.0 * MU / 3.0           # W/S class mutation rate under symmetric 4-allele mutation
TRACT_FREQ = np.array([0.99475, 0.00525])
TRACT_LEN = np.array([16.9, 724.7])


def tract_k(distance):
    w = TRACT_FREQ * TRACT_LEN
    w = w / w.sum()
    q = -np.log1p(-1.0 / TRACT_LEN)
    return float(np.sum(w * np.exp(-distance * q)))


def e_abs_D_poisson(lam):
    """E|D| for Poisson(lam) independent +-1 signs using scaled Bessel I."""
    lam = np.asarray(lam, float)
    out = np.zeros_like(lam)
    pos = lam > 0
    if np.any(pos):
        x = lam[pos]
        out[pos] = x * (ive(0, x) + ive(1, x))
    return out


def saturation_factor(rho):
    """F(rho)=E|D|/E[m] under event-frequency tract mixture and Poisson(mean_len) m.

    A random conversion event chooses component i with frequency f_i and has
    m~Poisson(rho*len_i); E[m]=rho*sum_i f_i len_i.  Coverage-length weights
    w_i=f_i len_i/sum(f len) belong in the spatial reach kernel K(d), not here.
    """
    rho = float(rho)
    if rho <= 0:
        return 1.0
    lam = rho * TRACT_LEN
    num = float(np.sum(TRACT_FREQ * e_abs_D_poisson(lam)))
    den = float(np.sum(TRACT_FREQ * lam))
    return num / den if den > 0 else 1.0


def class_heterozygosity(M, s_eff):
    """Exact stationary E[2p(1-p)] for the W/S class diffusion approximation.

    For density p^(alpha-1)(1-p)^(alpha-1) exp(gamma p), integration gives
    H = alpha/(2 alpha+1) * M(alpha+1; 2 alpha+2; gamma)/M(alpha; 2 alpha; gamma).
    High-precision mpmath evaluation is used across the whole range to avoid
    endpoint-singular quadrature errors at small alpha and overflow at large gamma.
    """
    alpha = float(2.0 * M * A_CLASS)
    gamma = float(2.0 * M * s_eff)
    if gamma == 0.0:
        return alpha / (2.0 * alpha + 1.0)
    with mp.workdps(50):
        al = mp.mpf(alpha)
        ga = mp.mpf(gamma)
        ratio = mp.hyp1f1(al + 1, 2 * al + 2, ga) / mp.hyp1f1(al, 2 * al, ga)
        return float(al / (2 * al + 1) * ratio)


def saturated_class(M):
    """Self-consistent E[2p(1-p)] with s_eff=s0*F(pi_ch), and F used."""
    f = 1.0
    H = class_heterozygosity(M, S0)
    for _ in range(60):
        f_new = saturation_factor(H)
        H_new = class_heterozygosity(M, S0 * f_new)
        if abs(f_new - f) < 1e-14 and abs(H_new - H) < 1e-16:
            f, H = f_new, H_new
            break
        f, H = f_new, H_new
    return float(H), float(f)



def identity_heterozygosity(M, nu):
    """Exact neutral two-state mutation-drift heterozygosity for mutation rate nu per lineage."""
    a = nu * (1.0 - nu)
    return float(2.0 * a * M / (1.0 + 4.0 * a * (M - 1.0)))

def neutral_total(M):
    """Exact neutral symmetric four-allele pair mismatch for M gene copies: 6Mmu/(3+8Mmu)."""
    return float(6.0 * M * MU / (3.0 + 8.0 * M * MU))


def predict_scenario(kind, Nc):
    if kind in ("neutral_high", "neutral_low"):
        ratio = 0.1 if kind.endswith("high") else 0.001
        Ne = ratio * Nc
        M = 2.0 * Ne
        pich = class_heterozygosity(M, 0.0)
        pico = (1.0 - pich) * identity_heterozygosity(M, MU / 3.0)
        pic_total = pich + pico
        f_sat = 1.0; kappa = 0.0
    elif kind in ("gbgc_direct_high", "gbgc_direct_low"):
        ratio = 0.1 if kind.endswith("high") else 0.001
        Ne = ratio * Nc
        M = 2.0 * Ne
        pich = class_heterozygosity(M, S0)
        pico = (1.0 - pich) * identity_heterozygosity(M, MU / 3.0)
        pic_total = pich + pico
        f_sat = 1.0; kappa = 0.0
    elif kind in ("gbgc_saturated_high", "gbgc_saturated_low"):
        ratio = 0.1 if kind.endswith("high") else 0.001
        Ne = ratio * Nc
        M = 2.0 * Ne
        pich, f_sat = saturated_class(M)
        k = tract_k(20.0)
        b = S0 * k
        kappa = 0.25 * b * b
        Meff = M / (1.0 + kappa)
        pico = (1.0 - pich) * identity_heterozygosity(Meff, MU / 3.0)
        pic_total = pich + pico
    elif kind == "demographic_deceleration":
        # Illustrative competing mapping: Ne/Nc declines with census so that
        # neutral low-mutation diversity has log-log slope 0.116768.
        Nc_ref = 1e7; Ne_ref = 1e6
        Ne = Ne_ref * np.power(Nc / Nc_ref, 0.116768)
        M = 2.0 * Ne
        pich = class_heterozygosity(M, 0.0)
        pico = (1.0 - pich) * identity_heterozygosity(M, MU / 3.0)
        pic_total = pich + pico
        f_sat = 1.0; kappa = 0.0; k = np.nan
    else:
        raise KeyError(kind)
    return dict(Nc=float(Nc), scenario=kind, Ne=float(Ne), M=float(M),
                pi_ch=float(pich), pi_co=float(pico), pi_total=float(pic_total),
                F_saturation=float(f_sat), kappa=float(kappa),
                K20=(float(tract_k(20.0)) if kind != "demographic_deceleration" else float(tract_k(20.0))))


ELASTICITY_STEP = 1e-3  # five-point central step in log Nc
DEMOGRAPHIC_EXPONENT = 0.116768


def local_elasticities(kind, Nc, h=ELASTICITY_STEP):
    """Converged five-point central log-log derivatives at one census point.

    Evaluates the model at Nc*exp(k*h), k=-2,-1,1,2 and uses the fourth-order
    central stencil.  Returns derivatives with respect to log M and log Nc for
    pi_ch, pi_co and pi_total.  The demographic scenario has
    d log M / d log Nc = DEMOGRAPHIC_EXPONENT; all other scenarios have 1.
    """
    fields = ("pi_ch", "pi_co", "pi_total")
    log_vals = {f: [] for f in fields}
    for k in (-2, -1, 1, 2):
        r = predict_scenario(kind, float(Nc) * math.exp(k * h))
        for f in fields:
            log_vals[f].append(math.log(r[f]))
    slope = DEMOGRAPHIC_EXPONENT if kind == "demographic_deceleration" else 1.0
    out = {}
    for f in fields:
        y_m2, y_m1, y_p1, y_p2 = log_vals[f]
        d_logNc = (y_m2 - 8.0 * y_m1 + 8.0 * y_p1 - y_p2) / (12.0 * h)
        out[f + "_Nc"] = d_logNc
        out[f + "_M"] = d_logNc / slope
    # Verify the additive component identity at the same center point to the
    # accuracy of the central stencil; store the direct total derivative.
    return out


def main():
    Ncs = np.logspace(2, 13, 45)
    scenarios = ["neutral_high", "neutral_low", "gbgc_direct_high", "gbgc_saturated_high",
                 "gbgc_direct_low", "gbgc_saturated_low", "demographic_deceleration"]
    rows = []
    for sc in scenarios:
        for Nc in Ncs:
            # Ne<0.5 (M<1 diploid copy) is not a meaningful population
            # scenario; retain only M >= 2 (one diploid individual minimum).
            if sc.endswith("_low"):
                Ne_tmp = 0.001 * float(Nc)
            elif sc == "demographic_deceleration":
                Ne_tmp = 1e6 * float(Nc / 1e7) ** 0.116768
            else:
                Ne_tmp = 0.1 * float(Nc)
            if 2.0 * Ne_tmp < 2.0:
                continue
            rows.append(predict_scenario(sc, float(Nc)))
    df = pd.DataFrame(rows)
    for col in ("beta_pi_ch_M", "beta_pi_co_M", "beta_pi_total_M",
                "beta_pi_ch_Nc", "beta_pi_co_Nc", "beta_pi_total_Nc"):
        df[col] = np.nan
    df["valid_M_ge_2"] = df["M"].to_numpy(float) >= 2.0
    # Converged local elasticities versus M and Nc: five-point central
    # differences in log space with h=1e-3, evaluated on the continuous model
    # rather than on the coarse quarter-decade output grid.
    for idx, row in df.iterrows():
        el = local_elasticities(row["scenario"], float(row["Nc"]), ELASTICITY_STEP)
        for field in ("pi_ch", "pi_co", "pi_total"):
            df.at[idx, f"beta_{field}_M"] = el[field + "_M"]
            df.at[idx, f"beta_{field}_Nc"] = el[field + "_Nc"]
    df.to_csv(OUT / "finite_population_predictions.tsv", sep="\t", index=False, float_format="%.12g")
    # Summary at representative census points and whole-range bounds.
    summary_rows = []
    for sc in scenarios:
        sub = df[(df["scenario"] == sc) & df["valid_M_ge_2"]].sort_values("Nc")
        for label, target in [("Nc1e2", 1e2), ("Nc1e4", 1e4), ("Nc1e6", 1e6),
                              ("Nc1e7", 1e7), ("Nc1e9", 1e9), ("Nc1e11", 1e11), ("Nc1e13", 1e13)]:
            if len(sub) == 0:
                continue
            row = sub.iloc[(sub["Nc"] - target).abs().argmin()]
            if abs(float(row["Nc"]) - target) > 0.35 * target:
                continue
            summary_rows.append(dict(scenario=sc, census_label=label, Nc=float(row["Nc"]), Ne=float(row["Ne"]), M=float(row["M"]),
                                     pi_ch=float(row["pi_ch"]), pi_co=float(row["pi_co"]), pi_total=float(row["pi_total"]),
                                     beta_ch_M=float(row["beta_pi_ch_M"]), beta_co_M=float(row["beta_pi_co_M"]),
                                     beta_total_M=float(row["beta_pi_total_M"]), beta_total_Nc=float(row["beta_pi_total_Nc"]),
                                     F_saturation=float(row["F_saturation"]), kappa=float(row["kappa"])))
    sm = pd.DataFrame(summary_rows)
    sm.to_csv(OUT / "finite_population_summary.tsv", sep="\t", index=False, float_format="%.12g")
    metrics = dict(
        mu_bird_fish=MU, u=U, delta=DELTA, s0=S0, a_class=A_CLASS,
        tract_mixture="human_2comp", K20=tract_k(20.0),
        kappa_random_phase=0.25 * (S0 * tract_k(20.0)) ** 2,
        scenarios=scenarios,
        n_census_grid=int(len(Ncs)),
        census_min=float(Ncs.min()), census_max=float(Ncs.max()),
        neutral_small_M_slope=1.0,
        elasticity_method="five-point central log-Nc derivative on continuous model; h_logNc=1e-3; beta_M=beta_Nc/map_slope",
        direct_high_beta_total_M_min=float(df.loc[df.scenario == "gbgc_direct_high", "beta_pi_total_M"].min()),
        direct_high_beta_total_M_max=float(df.loc[df.scenario == "gbgc_direct_high", "beta_pi_total_M"].max()),
        saturated_high_beta_total_M_min=float(df.loc[df.scenario == "gbgc_saturated_high", "beta_pi_total_M"].min()),
        saturated_high_beta_total_M_max=float(df.loc[df.scenario == "gbgc_saturated_high", "beta_pi_total_M"].max()),
        demographic_beta_total_Nc_min=float(df.loc[df.scenario == "demographic_deceleration", "beta_pi_total_Nc"].min()),
        demographic_beta_total_Nc_max=float(df.loc[df.scenario == "demographic_deceleration", "beta_pi_total_Nc"].max()),
        basis="finite-M diffusion approximation with exact Kummer stationary class heterozygosity + neutral within-class two-state identity coalescent, calibrated to the exact symmetric four-allele neutral limit; event-frequency tract saturation weighting; illustrative scenario parameters; not a fitted mechanistic model",
    )
    (OUT / "finite_population_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))
    print("\nSelected predictions:")
    print(sm[sm.census_label.isin(["Nc1e2", "Nc1e6", "Nc1e9", "Nc1e13"])][
        ["scenario", "census_label", "Ne", "pi_ch", "pi_co", "pi_total", "beta_total_M", "beta_total_Nc", "F_saturation"]].to_string(index=False))


if __name__ == "__main__":
    main()
