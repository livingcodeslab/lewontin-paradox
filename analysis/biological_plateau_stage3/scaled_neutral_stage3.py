#!/usr/bin/env python3
"""Residual neutral-background suppression under empirical matched-site GC bounds.

Adapts Stage 2's conservative continuous LP to the observed matched-site GC
envelope instead of the whole-genome GC range.  Background mutation-only
diversity at p_bg=0 is scaled by s while retaining its census elasticity.
Reports the maximum s (and required suppression factor 1/s) for each of the 608
defined cases, at coupling scales 0 and 1, with the direct matched-site
envelope and whole-genome sensitivity envelope.
"""
from __future__ import annotations
import os, sys, json, time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = HERE
sys.path.insert(0, S2)
import model as sm
import mixture as mx

def dense_case(d, gm, scale):
    d = d.sort_values("log10Nc").reset_index(drop=True)
    x = d.log10Nc.to_numpy(float); logN = x * np.log(10.0)
    T = d["T"].to_numpy(float); beta = d["beta"].to_numpy(float)
    eTb = d["T_err_base"].to_numpy(float); eBb = d["beta_err_base"].to_numpy(float)
    coup = d["coupling_err"].to_numpy(float); pmean = d["p_mean"].to_numpy(float)
    from scipy.interpolate import CubicSpline
    splT = CubicSpline(logN, T, bc_type="not-a-knot"); splB = CubicSpline(logN, beta, bc_type="not-a-knot")
    splP = CubicSpline(logN, pmean, bc_type="not-a-knot")
    logNd = mx.XD * np.log(10.0)
    Td = splT(logNd); bd = splB(logNd); pd = splP(logNd)
    eTb_d = np.interp(mx.XD, x, eTb); eBb_d = np.interp(mx.XD, x, eBb)
    cv = float(coup[0]); sv = sm.E_COUPLING_SLOPE_DEX if cv > 0 else 0.0
    cb = sm.coherent_bounds(Td, bd, eTb_d, eBb_d, float(scale), coupling=cv, coupling_slope_dex=sv)
    return dict(Tlo=cb["Tlo"], Thi=cb["Thi"], Blo=cb["beta_lo"], Bhi=cb["beta_hi"],
                pd=pd, T_large=float(d.T_large_census.iloc[0]))

def run_with_bounds(stat, grid, g_lo, g_hi, label):
    old_lo, old_hi = mx.GC_LO, mx.GC_HI
    mx.GC_LO, mx.GC_HI = float(g_lo), float(g_hi)
    rows = []
    by_combo = stat.groupby("combo_idx", sort=True)
    done = 0
    for idx, dcombo in by_combo:
        grow = grid.iloc[int(idx)]
        gm = sm.GeneralModel(float(grow.mu), float(grow.U), float(grow.delta))
        for scenario, d in dcombo.groupby("scenario", sort=True):
            a1 = dense_case(d, gm, 1.0)
            a0 = dense_case(d, gm, 0.0)
            f_lo = float(g_lo) / float(a1["pd"].min()); f_hi = float(g_hi) / float(a1["pd"].max())
            if f_lo > f_hi:
                s1 = s0 = 0.0; fs = np.nan; v1 = v0 = 0.0
            else:
                r1 = mx._scaled_neutral_max_lp(a1, gm, f_lo, f_hi)
                rr0 = mx._scaled_neutral_max_lp(a0, gm, f_lo, f_hi)
                s1 = float(r1["s_max"]); fs = float(r1["f_smax"])
                s0 = float(rr0["s_max"]); v1 = float(r1["dense_max_violation"])
                v0 = float(rr0["dense_max_violation"])
            rows.append(dict(
                combo_idx=int(idx), scenario=scenario, kind=str(d.kind.iloc[0]),
                delta=float(grow.delta), mu=float(grow.mu), U=float(grow.U),
                gc_bound_label=label, gc_bound_lo=float(g_lo), gc_bound_hi=float(g_hi),
                p_bg_fixed=0.0, background_scope="p_bg=0 fixed; infeasible means no positive s at tested p_bg only",
                f_comp_lo=f_lo, f_comp_hi=f_hi,
                s_max_scale1=s1, f_at_smax_scale1=fs,
                suppression_factor_scale1=(1.0 / s1 if s1 > 0 else np.inf),
                s_max_scale0=s0, suppression_factor_scale0=(1.0 / s0 if s0 > 0 else np.inf),
                dense_violation_scale1=v1, dense_violation_scale0=v0,
                feasible_s_scale1=bool(s1 > 0.0), feasible_s_scale0=bool(s0 > 0.0),
                s001_scale1=bool(s1 >= 0.01), s1_scale1=bool(s1 >= 1.0)))
            done += 1
    mx.GC_LO, mx.GC_HI = old_lo, old_hi
    return pd.DataFrame(rows)

def main():
    t0 = time.time()
    stat = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(REPO, "analysis/biological_plateau_stage1/stage1_parameter_grid.tsv"), sep="\t")[
        ["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    bsum = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    primary_lo, primary_hi = [float(x) for x in bsum["matched_empirical_envelope_union"]]
    rep_lo, rep_hi = [float(x) for x in bsum["representative_site_set_envelope"]]
    whole_lo, whole_hi = [float(x) for x in bsum["whole_genome_envelope"]]
    df_primary = run_with_bounds(stat, grid, primary_lo, primary_hi, "matched_empirical_union")
    df_rep = run_with_bounds(stat, grid, rep_lo, rep_hi, "representative_site_set_union")
    # whole-genome sensitivity (compare to Stage2 primary range)
    df_whole = run_with_bounds(stat, grid, whole_lo, whole_hi, "whole_genome_frozen")
    out = pd.concat([df_primary, df_rep, df_whole], ignore_index=True)
    out.to_csv(os.path.join(S3, "stage3_scaled_neutral.tsv"), sep="\t", index=False, float_format="%.12g")
    # compare with Stage 2 stored original
    s2 = pd.read_csv(os.path.join(S2, "stage2_mixture_summary.tsv"), sep="\t")[
        ["combo_idx", "scenario", "scaled_neutral_s_max_pbg0"]]
    comp = df_primary.merge(s2, on=["combo_idx", "scenario"], how="left")
    comp["delta_vs_stage2"] = comp.s_max_scale1 - comp.scaled_neutral_s_max_pbg0
    def summ(df, tag):
        pos = df[df.feasible_s_scale1]
        supp = df.suppression_factor_scale1.replace([np.inf], np.nan)
        return dict(
            label=tag, n_cases=int(len(df)),
            positive_feasible_n=int(df.feasible_s_scale1.sum()),
            s001_n=int(df.s001_scale1.sum()), s1_n=int(df.s1_scale1.sum()),
            s_max_range=[float(pos.s_max_scale1.min()), float(pos.s_max_scale1.max())] if len(pos) else [None, None],
            s_max_median=float(pos.s_max_scale1.median()) if len(pos) else None,
            suppression_range=[float(supp.min()), float(supp.max())] if supp.notna().any() else [None, None],
            suppression_median=float(supp.median()) if supp.notna().any() else None,
            scale0_positive_n=int(df.feasible_s_scale0.sum()),
            max_scale0_diff=float((df.s_max_scale1 - df.s_max_scale0).abs().max()),
            infeasible_n=int((~df.feasible_s_scale1).sum()))
    summary = dict(
        n_cases=608,
        background_p_bg_fixed=0.0,
        background_scope_note=("Scaled-neutral suppression fixes background composition p_bg=0 as in the Stage 2 "
                               "retained-elasticity LP; an infeasible row means no positive s at p_bg=0 only and does "
                               "not exclude p_bg>0 background mixtures."),
        primary_matched_empirical=summ(df_primary, "matched_empirical_union"),
        representative_matched_empirical=summ(df_rep, "representative_site_set_union"),
        whole_genome_sensitivity=summ(df_whole, "whole_genome_frozen"),
        stage2_comparison=dict(
            n_positive_changed=int(((comp.s_max_scale1 > 0) != (comp.scaled_neutral_s_max_pbg0 > 0)).sum()),
            max_abs_delta=float(comp.delta_vs_stage2.abs().max()),
            median_abs_delta=float(comp.delta_vs_stage2.abs().median())),
    )
    json.dump(summary, open(os.path.join(S3, "stage3_scaled_neutral_summary.json"), "w"), indent=2, default=lambda x: None)
    print(json.dumps(summary, indent=2), flush=True)

if __name__ == "__main__":
    main()
