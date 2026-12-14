#!/usr/bin/env python3
"""Compact numerical summary of phase2 directional-exposure outputs."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("run_dir", type=Path)
p.add_argument("--out", type=Path)
a = p.parse_args()
e = pd.read_csv(a.run_dir / "phase2_entries.tsv", sep="\t")
h = pd.read_csv(a.run_dir / "phase2_sign_hist.tsv", sep="\t")
ret = pd.read_csv(a.run_dir / "phase2_retention.tsv", sep="\t")
dens = pd.read_csv("results/vgp500/v1/swdef_audit/tract_opportunity.tsv", sep="\t")
dens = dens[["species", "pi_ch_core"]]
e = e.merge(dens, on="species", how="left")
rows = []

def add(row, **kw):
    row = dict(row)
    row.update(kw)
    rows.append(row)

for model in ("human_2comp", "short_only", "long_shift", "mean_only"):
    sub = e[e.model == model]
    for cat in (0, 1, 2):
        for _, r in sub[sub.cat == cat].iterrows():
            add(dict(kind="entry", cat=cat, model=model, species=r.species,
                     n_sites=r.n_sites, n_complete=r.n_complete,
                     complete_frac=r.complete_frac,
                     sign_meanAbs=r.sign_meanAbs, sign_B2=r.sign_meanB2,
                     sign_rms=r.sign_rms, null_sign_B2=r.null_sign_meanB2,
                     lin_meanAbs=r.lin_meanAbs, lin_B2=r.lin_meanB2,
                     null_lin_B2=r.null_lin_meanB2,
                     sat_meanAbs=r.sat_meanAbs,
                     ws_sign_opposed=r.get("ws_sign_opposes_single"),
                     ws_linear_opposed=r.get("ws_linear_opposes_single"),
                     null_ws_linear_opposed=r.get("null_ws_linear_opposes_single"),
                     pi_ch_core=r.pi_ch_core))
    # GC-conserving combination, weighted by the relevant site counts.
    gc = sub[sub.cat.isin([0, 1])]
    if len(gc):
        for _, r in gc.groupby("species"):
            w = r.n_complete
            linw = r.lin_all_n
            add(dict(kind="entry_gc", cat="GC-conserving", model=model,
                     species=r.species.iloc[0],
                     n_sites=int(r.n_sites.sum()),
                     n_complete=int(r.n_complete.sum()),
                     complete_frac=r.n_complete.sum()/r.n_sites.sum(),
                     sign_meanAbs=(r.sign_meanAbs*w).sum()/w.sum(),
                     sign_B2=(r.sign_sumB2.sum()/w.sum()),
                     sign_rms=np.sqrt(max(0, r.sign_sumB2.sum()/w.sum())),
                     null_sign_B2=(r.null_sign_sumB2.sum()/w.sum()),
                     lin_meanAbs=r.lin_all_sumAbs.sum()/linw.sum(),
                     lin_B2=(r.lin_all_sumB2.sum()/linw.sum()),
                     pi_ch_core=r.pi_ch_core.iloc[0]))
    # Per-entry distributions of the per-site |B| estimates.
    for (sp, cat), g in h[(h.model == model)].groupby(["species", "cat"]):
        if cat not in (0, 1, 2):
            continue
        counts = g.groupby("bin").n.sum().reindex(range(20), fill_value=0)
        total = counts.sum()
        if not total:
            continue
        cumulative = counts.cumsum()/total
        rec = dict(kind="hist", cat=cat, model=model, species=sp)
        for q in (.1,.25,.5,.75,.9,.95,.99):
            b = int((cumulative >= q).idxmax())
            rec[f"hist_q{int(q*100)}"] = (b+.5)/20
        rec["hist_meanAbs"] = float(sum((counts.index+.5)/20*counts)/total)
        rows.append(rec)

out = pd.DataFrame(rows)
if a.out:
    out.to_csv(a.out, sep="\t", index=False)

pd.set_option("display.max_rows", 200)
for cat in (0,1,2,"GC-conserving"):
    z = out[(out.kind == "entry_gc") & (out.cat == cat) & (out.model == "human_2comp")]
    if len(z):
        print("\nGC-conserving combined, human model, n=",len(z))
        print(z[["sign_meanAbs","sign_B2","null_sign_B2","lin_meanAbs","lin_B2","null_lin_B2"]].describe().to_string())
        for y in ("sign_B2","null_sign_B2","lin_B2","null_lin_B2"):
            print("Spearman with core W/S density", y,
                  spearmanr(z["pi_ch_core"], z[y]).statistic)
for cat in (0,1,2):
    z = out[(out.kind == "entry") & (out.cat == cat) & (out.model == "human_2comp")]
    if len(z):
        print("\nCAT",cat,"n",len(z))
        print(z[["sign_meanAbs","sign_B2","null_sign_B2","lin_meanAbs","lin_B2","null_lin_B2","ws_sign_opposed","ws_linear_opposed"]].median().to_string())
print("\nRETENTION (attempt-weighted)")
print(ret.groupby(["component","cat"])[ ["attempts","valid"] ].sum().assign(
    retention=lambda x: x.valid/x.attempts).to_string())
