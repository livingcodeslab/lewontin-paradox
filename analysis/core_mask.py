#!/usr/bin/env python3
"""Classify 1 Mb windows into core/fringe/junk and write core masks.

The classifier is the one in analysis/two_compartment.R: species-relative
(per pair-direction) median density d0 and transition-fraction baseline ts0
are computed from the window census itself, then

    core   = density <= 2*d0
    fringe = density > 2*d0 and ts >= ts0 - 0.05
    junk   = density > 2*d0 and ts <  ts0 - 0.05

A core mask lists every window with a 0/1 class, which vc_count_tract uses
to emit a core-only histogram alongside the all-site histogram. Window and
mask generation are separate so the masks can be validated against the
committed two_compartment_1mb.tsv before any tract rerun.

Usage:
  core_mask.py --outdir MASKDIR --summary SUMMARY.tsv WINDOW.win [WINDOW.win ...]
  core_mask.py --all-dir WINDOWDIR --outdir MASKDIR --summary SUMMARY.tsv
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

COLS = ["seq", "start", "end", "aligned", "AT", "CG", "AG", "CT", "AC", "GT",
        "cpg", "cpgAT", "cpgCG"]
METRICS = ["n_win", "aligned", "mm", "f_core", "f_fringe", "f_junk",
           "pi_core", "pi_fringe", "pi_junk", "ts_core", "ts_fringe",
           "ts_junk", "ratio_core", "ratio_fringe"]

def canon(s):
    return s.rsplit("#", 1)[-1]

def load_species_map():
    """Best-effort pair-direction -> species map for summary validation."""
    paths = [Path("results/vgp500/v1/variant_classes/all.tsv"),
             Path("/moosefs/erikg/vgp/pri_alt/results/variant_classes_swdef/all_swdef.tsv")]
    mp = {}
    for p in paths:
        if not p.exists():
            continue
        try:
            d = pd.read_csv(p, sep="\t", dtype=str)
        except Exception:
            continue
        qcol = "asm_query" if "asm_query" in d else "query"
        tcol = "asm_target" if "asm_target" in d else "target"
        if "species" not in d:
            continue
        for q, t, sp in zip(d[qcol], d[tcol], d["species"]):
            mp[f"{q}_vs_{t}"] = sp
    inv = Path("/moosefs/erikg/vgp/pri_alt/pair_inventory_species.tsv")
    if inv.exists():
        d = pd.read_csv(inv, sep="\t", dtype=str)
        for a, b, sp in zip(d["acc_a"], d["acc_b"], d["org_a"]):
            mp.setdefault(f"{a}_vs_{b}", sp)
            mp.setdefault(f"{b}_vs_{a}", sp)
    return mp

def classify(w):
    """Return comp array and per-direction metrics, matching two_compartment.R."""
    w = w.copy()
    w["mm"] = w[["AT", "CG", "AG", "CT", "AC", "GT"]].sum(axis=1)
    w["dens"] = w["mm"] / np.maximum(1, w["aligned"])
    w["ts"] = (w["AG"] + w["CT"]) / np.maximum(1, w["mm"])
    good = w["aligned"] > 10000
    d0 = w.loc[good, "dens"].median()
    if not np.isfinite(d0) or d0 == 0:
        return None, None
    ts0 = w.loc[(w["dens"] <= 2 * d0) & (w["mm"] > 0), "ts"].median()
    if not np.isfinite(ts0):
        ts0 = 0.5
    hi = w["dens"] > 2 * d0
    comp = np.where(~hi, "core", np.where(w["ts"] >= ts0 - 0.05, "fringe", "junk"))
    w["comp"] = comp
    aligned = w["aligned"].sum()
    mm = w["mm"].sum()
    def sm(col, mask):
        return w.loc[mask, col].sum()
    core = w["comp"] == "core"; fringe = w["comp"] == "fringe"; junk = w["comp"] == "junk"
    den_core = max(1, sm("aligned", core)); den_fringe = max(1, sm("aligned", fringe))
    mm_core = sm("mm", core); mm_fringe = sm("mm", fringe)
    metrics = dict(
        n_win=len(w), aligned=aligned, mm=mm,
        f_core=sm("aligned", core) / max(1, aligned),
        f_fringe=sm("aligned", fringe) / max(1, aligned),
        f_junk=sm("aligned", junk) / max(1, aligned),
        pi_core=mm_core / den_core,
        pi_fringe=mm_fringe / den_fringe,
        pi_junk=sm("mm", junk) / max(1, sm("aligned", junk)),
        ts_core=sm("AG", core) / max(1, mm_core) + sm("CT", core) / max(1, mm_core),
        ts_fringe=sm("AG", fringe) / max(1, mm_fringe) + sm("CT", fringe) / max(1, mm_fringe),
        ts_junk=sm("AG", junk) / max(1, sm("mm", junk)) + sm("CT", junk) / max(1, sm("mm", junk)),
        ratio_core=(sm("AG", core) + sm("CT", core) + sm("AC", core) + sm("GT", core)) /
                   max(1, sm("AT", core) + sm("CG", core)),
        ratio_fringe=(sm("AG", fringe) + sm("CT", fringe) + sm("AC", fringe) + sm("GT", fringe)) /
                     max(1, sm("AT", fringe) + sm("CG", fringe)),
    )
    return w, metrics

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--summary")
    ap.add_argument("--all-dir", action="append", default=[])
    ap.add_argument("windows", nargs="*")
    a = ap.parse_args()
    files = []
    for d in a.all_dir:
        files.extend(sorted(Path(d).glob("*.win")))
    files.extend(Path(x) for x in a.windows)
    if not files:
        ap.error("no window files supplied")
    outdir = Path(a.outdir); outdir.mkdir(parents=True, exist_ok=True)
    species_map = load_species_map()
    rows = []
    for f in files:
        stem = f.name[:-4] if f.name.endswith(".win") else f.stem
        try:
            w = pd.read_csv(f, sep="\t", header=None, names=COLS)
        except Exception as e:
            print(f"SKIP {f}: {e}")
            continue
        wc, metrics = classify(w)
        out = outdir / f"{stem}.core.bed"
        with open(out, "w") as fh:
            if wc is None:
                # No estimable baseline: conservatively exclude every window.
                for r in w.itertuples(index=False):
                    fh.write(f"{canon(r.seq)}\t{r.start}\t{r.end}\t0\n")
                continue
            for r in wc.itertuples(index=False):
                fh.write(f"{canon(r.seq)}\t{r.start}\t{r.end}\t{1 if r.comp == 'core' else 0}\n")
        if metrics is not None:
            metrics["species"] = species_map.get(stem, "?")
            metrics["pair_dir"] = stem
            rows.append(metrics)
    if a.summary and rows:
        d = pd.DataFrame(rows)
        agg = d.groupby("species")[METRICS].mean()
        agg.to_csv(a.summary, sep="\t")
        print(f"wrote {len(rows)} direction masks; species summary {a.summary}")
    else:
        print(f"wrote masks to {outdir}")

if __name__ == "__main__":
    main()
