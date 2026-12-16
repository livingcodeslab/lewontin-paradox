#!/usr/bin/env python3
"""Scaling of center diversity under linked conversion pseudoselection.

Uses the exact two-locus pair-genealogy solver `reduced()` from
passenger_reference.py (four flank haplotype counts + two ancestral center
lineages). Fixed per-generation rates: s = 0.25 (marker drive), alpha = 1/8
(S->W), beta = 1/16 (W->S), nu = 0.01 (symmetric center mutation).

Arms (fixture parameters, not estimates):
  neutral     s = 0                  (control, T = M required)
  gbgc_ctrl   s = 0.25, k = 0        (flanks biased; center fair)
  linked      s = 0.25, k = 1, r = 0 (whole-tract winner shared with center)
  linked_long linked with k from the paper's human tract-length mixture and
              r = 0 (conditional co-coverage at spacing d computed by K(d)).

Outputs results/vgp500/v1/passenger_scaling.tsv and a figure.
"""
import sys, csv, math
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from passenger_reference import reduced

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/vgp500/v1"
FIG = OUT / "figs"

# Paper tract-length mixture (tract_opportunity.R): geometric components.
F = np.array([0.99475, 0.00525])
M_LEN = np.array([16.9, 724.7])

def K(d):
    d = np.asarray(d, dtype=float)
    return np.sum(F[None, :] * M_LEN[None, :] * (1 - 1 / M_LEN[None, :]) ** d, axis=1) / np.sum(F * M_LEN)

def main():
    M_grid = [4, 8, 16, 32, 64, 128, 256, 512]
    alpha, beta, nu, s = 0.125, 0.0625, 0.01, 0.25
    rows = []
    arms = [
        ("neutral", 0.0, 0.0, 0.0),
        ("gbgc_ctrl", s, 0.0, 0.0),
        ("linked", s, 1.0, 0.0),
        ("linked_r0.125", s, 1.0, 0.125),
    ]
    for name, ss, kk, rr in arms:
        for M in M_grid:
            T, H, pi = reduced(M, ss, kk, rr, alpha, beta, nu)
            rows.append(dict(arm=name, M=M, s=ss, k=kk, r=rr, T=T, T_over_M=T / M, H=H))
    # spacings: conditional co-coverage k = K(d) at a few separations (bp)
    for d in [1.0, 5.0, 10.0, 20.0, 30.0, 50.0, 100.0]:
        kk = float(K(d)[0])
        for M in M_grid:
            T, H, pi = reduced(M, s, kk, 0.0, alpha, beta, nu)
            rows.append(dict(arm=f"spacing_{int(d)}", M=M, s=s, k=kk, r=0.0,
                             T=T, T_over_M=T / M, H=H))
    # log-log slopes of T vs M within size windows
    def slope(arm, lo, hi):
        xs = [(r["M"], r["T"]) for r in rows if r["arm"] == arm and lo <= r["M"] <= hi]
        if len(xs) < 2:
            return float("nan")
        lx = np.log(np.array([x for x, _ in xs], float))
        ly = np.log(np.array([y for _, y in xs], float))
        return float(np.polyfit(lx, ly, 1)[0])
    for r in rows:
        r["slope_4_32"] = slope(r["arm"], 4, 32)
        r["slope_32_256"] = slope(r["arm"], 32, 256)
        r["slope_256_512"] = slope(r["arm"], 256, 512)
        # dimensionless scaled rates (fixed per-generation rates; not matched)
        r["Ms"] = r["M"] * r["s"]
        r["Malpha"] = r["M"] * alpha
        r["Mbeta"] = r["M"] * beta
        r["Mnu"] = r["M"] * nu
        r["Mr"] = r["M"] * r["r"]
    OUT.mkdir(parents=True, exist_ok=True)
    cols = ["arm", "M", "s", "k", "r", "T", "T_over_M", "H",
            "slope_4_32", "slope_32_256", "slope_256_512",
            "Ms", "Malpha", "Mbeta", "Mnu", "Mr"]
    with open(OUT / "passenger_scaling.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    # figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.4))
    arms0 = ["neutral", "gbgc_ctrl", "linked", "linked_r0.125"]
    labels = {"neutral": "neutral (s=0)", "gbgc_ctrl": "gBGC control (k=0)",
              "linked": "linked (k=1, r=0)", "linked_r0.125": "linked (r=0.125)"}
    for arm in arms0:
        d = [r for r in rows if r["arm"] == arm]
        ax[0].plot([r["M"] for r in d], [r["T"] for r in d], "o-", label=labels[arm])
        ax[1].plot([r["M"] for r in d], [r["T_over_M"] for r in d], "o-", label=labels[arm])
        ax[2].plot([r["M"] for r in d], [r["H"] for r in d], "o-", label=labels[arm])
    ax[0].plot(M_grid, M_grid, "k--", lw=1, label="T = M")
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel("M = 2N"); ax[0].set_ylabel("mean centre pair coalescence T")
    ax[1].set_xscale("log"); ax[1].set_xlabel("M"); ax[1].set_ylabel("T / M")
    ax[1].axhline(1.0, ls="--", lw=1)
    ax[2].set_xscale("log"); ax[2].set_xlabel("M"); ax[2].set_ylabel("H_* (nu=0.01)")
    ax[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "fig_passenger_scaling.pdf")
    fig.savefig(FIG / "fig_passenger_scaling.png", dpi=150)
    # verdict summary printed
    print("arm\tM\tT\tT/M\tslope32_256")
    for arm in arms0:
        for r in rows:
            if r["arm"] == arm and r["M"] in (32, 256, 512):
                print(f"{arm}\t{r['M']}\t{r['T']:.5f}\t{r['T_over_M']:.6f}\t{r['slope_32_256']:.4f}\t{r['slope_256_512']:.4f}")
    for r in rows:
        if r["arm"].startswith("spacing") and r["M"] == 256:
            print(f"{r['arm']}\t{r['k']:.4f}\t{r['T_over_M']:.4f}")

if __name__ == "__main__":
    main()
