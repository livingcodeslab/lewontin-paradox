#!/usr/bin/env python3
"""Stage 4 stress tests and explicit dispositions for Stage 3 carried-forward tensions.

Runs deterministic, reproducible sensitivity analyses:
  1. legacy benchmark estimand sensitivity (four definitions);
  2. sparse coordinate-only subset influence and support-size thresholds;
  3. residual exact-core composition bounds and adequacy;
  4. focal-site partial-identification bounds;
  5. empirical census endpoint/grid-resolution verification.
"""
from __future__ import annotations
import os, sys, json, math, hashlib
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
S2 = os.path.join(REPO, "analysis", "biological_plateau_stage2")
S3 = os.path.join(REPO, "analysis", "biological_plateau_stage3")
S1 = os.path.join(REPO, "analysis", "biological_plateau_stage1")
S4 = HERE
sys.path.insert(0, S2); sys.path.insert(0, S3)
import model as sm
import model_requirements as mr

REQUIRED_GC_ASYM = 0.9853552148008142
REQUIRED_GC_SYM = 0.992012170290236


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main():
    # ---------- 1. Benchmark estimand sensitivity ----------
    ms = pd.read_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t")
    md = pd.read_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t")
    cd = pd.read_csv(os.path.join(S2, "stage2_empirical_core_denominators.tsv"), sep="\t")
    msi = ms.set_index("species_key")
    all_dir = md.groupby("species_key")
    fr = md[md.is_frozen_gc_pair.astype(bool)]
    fro = fr.groupby("species_key")
    benchmark_defs = {
        "original_direction_mean": cd.set_index("species_key")["pi_core_mean"],
        "all187_base_weighted": all_dir.legacy_core_mm.sum() / all_dir.legacy_core_aligned.sum(),
        "frozen_pair_base_weighted": fro.legacy_core_mm.sum() / fro.legacy_core_aligned.sum(),
        "direction_median": all_dir.legacy_pi_core.median(),
    }
    bdf = pd.DataFrame({"species_key": msi.index,
                        "in_figure_data": msi.in_figure_data.astype(bool).values,
                        "matched_core_pi": msi.matched_core_pi.values,
                        "exact_pair_pi_snv_mean": msi.exact_pair_pi_snv_mean.values})
    benchmark_summary = {}
    for name, b in benchmark_defs.items():
        b = b.reindex(msi.index).astype(float)
        ratio_mb = msi.matched_core_pi / b
        ratio_be = b / msi.exact_pair_pi_snv_mean
        flag_mb = msi.matched_core_pi < b
        flag_be = b < msi.exact_pair_pi_snv_mean
        bdf[name] = b.values
        bdf[name + "_matched_over_benchmark"] = ratio_mb.values
        bdf[name + "_benchmark_over_exact"] = ratio_be.values
        bdf[name + "_matched_below_benchmark"] = flag_mb.values
        bdf[name + "_benchmark_below_exact"] = flag_be.values
        fig = msi.in_figure_data.astype(bool)
        benchmark_summary[name] = dict(
            matched_below_benchmark_n=int(flag_mb.sum()),
            benchmark_below_exact_n=int(flag_be.sum()),
            figure_matched_below_n=int(flag_mb[fig].sum()),
            figure_benchmark_below_exact_n=int(flag_be[fig].sum()),
            median_matched_over_benchmark=float(ratio_mb.median()),
            median_benchmark_over_exact=float(ratio_be.median()),
            benchmark_min=float(b.min()), benchmark_max=float(b.max()))
    bdf.to_csv(os.path.join(S4, "stage4_benchmark_sensitivity.tsv"), sep="\t", index=False, float_format="%.12g")
    flag_mb_mat = pd.DataFrame({k: bdf[k + "_matched_below_benchmark"] for k in benchmark_defs})
    flag_be_mat = pd.DataFrame({k: bdf[k + "_benchmark_below_exact"] for k in benchmark_defs})
    vary_mb = bdf.loc[flag_mb_mat.nunique(axis=1) > 1, "species_key"].tolist()
    vary_be = bdf.loc[flag_be_mat.nunique(axis=1) > 1, "species_key"].tolist()
    ratio_mat = pd.DataFrame({k: bdf[k + "_matched_over_benchmark"] for k in benchmark_defs})
    bench_ratio_mat = pd.DataFrame({k: bdf[k + "_benchmark_over_exact"] for k in benchmark_defs})
    bench_summary = dict(
        definitions=benchmark_summary,
        variable_matched_below_species=vary_mb,
        variable_benchmark_below_exact_species=vary_be,
        matched_below_species_all_definitions_n=int((flag_mb_mat.all(axis=1)).sum()),
        matched_not_below_any_definition_n=int((~flag_mb_mat.any(axis=1)).sum()),
        exact_pair_above_matched_core_all_definitions=int((msi.exact_pair_pi_snv_mean > msi.matched_core_pi).sum()),
        spearman_ratios=ratio_mat.corr(method="spearman").round(12).to_dict(),
        spearman_benchmark_over_exact=bench_ratio_mat.corr(method="spearman").round(12).to_dict(),
        across_definition_ratio_spread=dict(
            max_over_min_min=float((ratio_mat.max(axis=1) / ratio_mat.min(axis=1)).min()),
            max_over_min_median=float((ratio_mat.max(axis=1) / ratio_mat.min(axis=1)).median()),
            max_over_min_max=float((ratio_mat.max(axis=1) / ratio_mat.min(axis=1)).max())),
        tursiops=dict(original=float(msi.loc["tursiops_truncatus", "legacy_benchmark_pi_core_original"]),
                      frozen_weighted=float(msi.loc["tursiops_truncatus", "legacy_benchmark_pi_core_frozen_weighted"]),
                      all187_weighted=float(msi.loc["tursiops_truncatus", "legacy_benchmark_pi_core_all187_weighted"]),
                      original_over_exact=float(msi.loc["tursiops_truncatus", "legacy_pi_core_over_exact_pair_mean"]),
                      frozen_over_exact=float(msi.loc["tursiops_truncatus", "legacy_frozen_weighted_over_exact_pair_mean"])),
        saimiri=dict(original=float(msi.loc["saimiri_boliviensis", "legacy_benchmark_pi_core_original"]),
                     all187_weighted=float(msi.loc["saimiri_boliviensis", "legacy_benchmark_pi_core_all187_weighted"]),
                     matched_core=float(msi.loc["saimiri_boliviensis", "matched_core_pi"])))
    json.dump(bench_summary, open(os.path.join(S4, "stage4_benchmark_sensitivity.json"), "w"), indent=2)

    # ---------- 2. Sparse site-set influence / support thresholds ----------
    bsum = json.load(open(os.path.join(S3, "stage3_bounds_summary.json")))
    coord_dir = pd.read_csv(os.path.join(S3, "stage3_coordinate_overlap.tsv"), sep="\t")
    coord_sp = pd.read_csv(os.path.join(S3, "stage3_coordinate_overlap_species.tsv"), sep="\t")
    obs = []
    for r in coord_dir.itertuples(index=False):
        if str(r.coordinate_only_status) != "ok":
            continue
        for mask, sup, qcol, tcol, ccol in [
            ("all", int(r.callable), "all_query_gc_frac", "all_target_gc_frac", "all_gc_combined"),
            ("core", int(r.core_callable), "core_query_gc_frac", "core_target_gc_frac", "core_gc_combined")]:
            if sup <= 0:
                continue
            for metric, col in [("query", qcol), ("target", tcol), ("combined", ccol)]:
                val = getattr(r, col)
                if pd.notna(val):
                    obs.append(dict(source="coord_direction", species_key=r.species_key,
                                    direction=r.direction, mask=mask, metric=metric,
                                    support=sup, gc_fraction=float(val)))
    for r in coord_sp.itertuples(index=False):
        for mask, sup, col in [("all", int(r.callable), "all_gc_combined"),
                               ("core", int(r.core_callable), "core_gc_combined")]:
            if sup > 0 and pd.notna(getattr(r, col)):
                obs.append(dict(source="coord_species", species_key=r.species_key,
                                direction="", mask=mask, metric="combined",
                                support=sup, gc_fraction=float(getattr(r, col))))
    odf = pd.DataFrame(obs).sort_values(["gc_fraction", "source", "species_key", "direction", "mask", "metric"]).reset_index(drop=True)
    odf.to_csv(os.path.join(S4, "stage4_site_set_observations.tsv"), sep="\t", index=False, float_format="%.12g")
    rep_lo, rep_hi = [float(x) for x in bsum["representative_site_set_envelope"]]
    all_lo, all_hi = [float(x) for x in bsum["matched_empirical_envelope_union"]]
    thresholds = [0, 50, 100, 250, 500, 1000, 2000, 5000, 10000, 50000, 100000]
    thr_rows = []
    for t in thresholds:
        sub = odf[odf.support >= t]
        if len(sub):
            c_lo = float(sub.gc_fraction.min()); c_hi = float(sub.gc_fraction.max())
            u_lo = min(rep_lo, c_lo); u_hi = max(rep_hi, c_hi)
        else:
            c_lo = c_hi = np.nan; u_lo = rep_lo; u_hi = rep_hi
        thr_rows.append(dict(min_support=int(t), n_coord_observations=int(len(sub)),
                             n_coord_directions=int(sub.direction[sub.direction != ""].nunique()),
                             coord_gc_min=c_lo, coord_gc_max=c_hi,
                             union_gc_min=u_lo, union_gc_max=u_hi,
                             gap_required_asym_min=REQUIRED_GC_ASYM - u_hi,
                             union_max_below_required=bool(u_hi < REQUIRED_GC_ASYM)))
    thr_df = pd.DataFrame(thr_rows)
    thr_df.to_csv(os.path.join(S4, "stage4_site_set_thresholds.tsv"), sep="\t", index=False, float_format="%.12g")
    top = odf.sort_values(["gc_fraction", "support"], ascending=[False, True]).head(15)
    top.to_csv(os.path.join(S4, "stage4_site_set_extremes.tsv"), sep="\t", index=False, float_format="%.12g")
    site_summary = dict(representative_envelope=[rep_lo, rep_hi], all_recovered_envelope=[all_lo, all_hi],
                        required_gc_asym=REQUIRED_GC_ASYM, required_gc_sym=REQUIRED_GC_SYM,
                        gap_representative=REQUIRED_GC_ASYM - rep_hi,
                        gap_all_recovered=REQUIRED_GC_ASYM - all_hi,
                        threshold_table_rows=thr_rows,
                        all_threshold_union_max_below_required=bool(thr_df.union_max_below_required.all()),
                        total_coordinate_only_callable=int(coord_dir.callable.sum()),
                        total_coordinate_only_core_callable=int(coord_dir.core_callable.sum()),
                        max_contributor={k: (float(top.iloc[0][k]) if k == "gc_fraction" else
                                              (int(top.iloc[0][k]) if k == "support" else str(top.iloc[0][k]))) for k in ["gc_fraction", "support", "species_key", "direction", "mask", "metric", "source"]},
                        )
    # include Stage3 scaled summary directly
    s3_s = json.load(open(os.path.join(S3, "stage3_scaled_neutral_summary.json")))
    site_summary["stage3_scaled_neutral_summary"] = {
        "all_recovered": s3_s["primary_matched_empirical"],
        "representative": s3_s["representative_matched_empirical"],
        "whole_genome": s3_s["whole_genome_sensitivity"]}
    json.dump(site_summary, open(os.path.join(S4, "stage4_site_set_summary.json"), "w"), indent=2,
              default=lambda x: None)

    # ---------- 3. Residual exact-core bounds / adequacy ----------
    rsum = json.load(open(os.path.join(S3, "stage3_residual_summary.json")))
    rb = bsum["residual_cross_branch_analysis"]
    res_rows = []
    for label, block, bblock in [("all187", rsum["all187"], rb["all187"]),
                                 ("frozen_pair_directions", rsum["frozen_species_direction_sums"], rb["frozen_pair_directions"])]:
        res_rows.append(dict(scope=label,
            exact_core_callable=int(block["exact_core"]["callable"]),
            recovered_both_callable=int(block["recovered_both"]["callable"]),
            residual_callable=int(block["residual"]["callable"]),
            residual_gc_frac=float(block["residual"]["gc_frac"]),
            residual_pi=float(block["residual"]["pi"]),
            matched_outside_joint_callable=int(block["matched_outside_joint"]["callable"]),
            matched_outside_joint_gc_frac=float(block["matched_outside_joint"]["gc_frac"]),
            matched_outside_joint_pi=float(block["matched_outside_joint"]["pi"]),
            unmatched_residual_callable=int(block["unmatched_residual"]["callable"]),
            unmatched_residual_gc_frac=float(block["unmatched_residual"]["gc_frac"]),
            unmatched_residual_pi=float(block["unmatched_residual"]["pi"]),
            unmatched_target_bound_lo=float(bblock["unmatched_residual_target_gc_bound"][0]),
            unmatched_target_bound_hi=float(bblock["unmatched_residual_target_gc_bound"][1]),
            unmatched_combined_bound_lo=float(bblock["unmatched_residual_combined_gc_bound"][0]),
            unmatched_combined_bound_hi=float(bblock["unmatched_residual_combined_gc_bound"][1]),
            informative_directions=int(bblock["directions_with_informative_unmatched_target_bound"]),
            direction_count=int(len(coord_dir)),
            required_gc_asym=REQUIRED_GC_ASYM,
            gap_required_minus_unmatched_upper=REQUIRED_GC_ASYM - float(bblock["unmatched_residual_combined_gc_bound"][1]),
            upper_below_required=bool(float(bblock["unmatched_residual_combined_gc_bound"][1]) < REQUIRED_GC_ASYM)))
    res_df = pd.DataFrame(res_rows)
    res_df.to_csv(os.path.join(S4, "stage4_residual_bounds.tsv"), sep="\t", index=False, float_format="%.12g")
    residual_summary = dict(scopes=res_rows,
        identities={
            "all187_residual_sum": 11924063374 + 7607199763,
            "all187_recovered_plus_residual": 191731029611 + 19531263137,
            "all187_exact_core": 211262292748,
            "frozen_residual_sum": 10973037813 + 7534432461,
            "frozen_recovered_plus_residual": 185290115752 + 18507470274,
            "frozen_exact_core": 203797586026},
        unresolved_per_site_coordinates_bases=int(rsum["all187"]["unmatched_residual"]["callable"]),
        missing_data="per-base target/query coordinates for unmatched residual bases and a complete cross-branch coordinate/mask crosswalk")
    json.dump(residual_summary, open(os.path.join(S4, "stage4_residual_bounds.json"), "w"), indent=2)

    # ---------- 4. Focal-site partial identification bounds ----------
    P_lo = float(bsum["whole_genome_envelope"][0]); P_hi = float(bsum["whole_genome_envelope"][1])
    fgrid = [0.0001, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.12, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0]
    frows = []
    for label, (E_lo, E_hi) in [("representative", (rep_lo, rep_hi)),
                                 ("all_recovered", (all_lo, all_hi))]:
        fmin = max(0.0, (E_hi - P_lo) / (REQUIRED_GC_ASYM - P_lo)) if REQUIRED_GC_ASYM > P_lo else np.nan
        for f in fgrid:
            lo = (E_lo - (1.0 - f) * P_hi) / f
            hi = (E_hi - (1.0 - f) * P_lo) / f
            lo_c = min(max(lo, 0.0), 1.0); hi_c = min(max(hi, 0.0), 1.0)
            if hi_c < lo_c:
                lo_c = hi_c = np.nan
            # unconstrained nonfocal composition P in [0, 1]
            lo_u = max(0.0, (E_lo - (1.0 - f)) / f) if f > 0 else 0.0
            hi_u = min(1.0, E_hi / f) if f > 0 else 1.0
            frows.append(dict(envelope=label, f=float(f), p_f_lo=lo_c, p_f_hi=hi_c,
                              width=(hi_c - lo_c) if np.isfinite(lo_c) else np.nan,
                              unconstrained_p_f_lo=lo_u, unconstrained_p_f_hi=hi_u,
                              unconstrained_width=hi_u - lo_u,
                              excludes_required_gc=bool(np.isfinite(hi_c) and hi_c < REQUIRED_GC_ASYM),
                              f_min_to_exclude_required=float(fmin)))
    fdf = pd.DataFrame(frows)
    fdf.to_csv(os.path.join(S4, "stage4_focal_bounds.tsv"), sep="\t", index=False, float_format="%.12g")
    fsummary = dict(nonfocal_constraint=[P_lo, P_hi], required_gc_asym=REQUIRED_GC_ASYM,
        unconstrained_nonfocal_model="p_f in [max(0,(E_lo-(1-f))/f), min(1,E_hi/f)] for f>0; at f=1 the interval collapses to the aggregate envelope [E_lo,E_hi], which is generally not a point",
        unconstrained_interval_at_f1={"representative": [rep_lo, rep_hi], "all_recovered": [all_lo, all_hi]},
        f_min_to_exclude_required={"representative": float((rep_hi - P_lo) / (REQUIRED_GC_ASYM - P_lo)),
                                    "all_recovered": float((all_hi - P_lo) / (REQUIRED_GC_ASYM - P_lo))},
        grid_rows=frows,
        missing_data="independent per-site focal copying/dispatching annotation (or independently measured focal fraction and nonfocal composition)")
    json.dump(fsummary, open(os.path.join(S4, "stage4_focal_bounds.json"), "w"), indent=2)

    # ---------- 5. Census endpoint / grid-resolution verification ----------
    st = pd.read_csv(os.path.join(S2, "stage2_stationary.tsv"), sep="\t")
    gridpar = pd.read_csv(os.path.join(S1, "stage1_parameter_grid.tsv"), sep="\t")[["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    prow = gridpar.iloc[60]
    gm = sm.GeneralModel(float(prow.mu), float(prow.U), float(prow.delta))
    d = st[(st.combo_idx == 60) & (st.scenario == "permanent_g0.014")].sort_values("log10Nc")
    L = math.log10(1618744682.0)
    def bg_grid(mu, pb, X):
        Nc = 10.0 ** X
        T0 = mr.T_bg_vec(mu, pb, Nc=Nc)
        def beta_at(h):
            return (mr.T_bg_vec(mu, pb, Nc=Nc * math.exp(h)) - mr.T_bg_vec(mu, pb, Nc=Nc * math.exp(-h))) / (2.0 * h) / T0
        b1 = beta_at(5e-4); b2 = beta_at(1e-3)
        return T0, b1, np.abs(b1 - b2) + 1e-13
    orig_XD, orig_NC, orig_mask = mr.XD.copy(), mr.NC_D.copy(), mr.EMP_MASK.copy()
    ep_rows = []
    base = np.linspace(8.0, 13.0, 4001)
    grids = [("truncated_4001", base),
             ("exact_endpoint_4002", np.unique(np.concatenate([base, [L]]))),
             ("refined_8002", np.unique(np.concatenate([np.linspace(8.0, 13.0, 8001), [L]])))]
    for name, X in grids:
        mr.XD = X; mr.NC_D = 10.0 ** X; mr.EMP_MASK = X <= L + 1e-12
        a1 = mr.dense_case(d, gm, 1.0)
        Ts = []; Bs = []; Es = []
        for pb in mr.P_BG_GRID:
            T, b, e = bg_grid(float(prow.mu), float(pb), X); Ts.append(T); Bs.append(b); Es.append(e)
        m1e = mr.eval_bounds(a1, np.vstack(Ts), np.vstack(Bs), np.vstack(Es), mr.P_BG_GRID, mr.EMP_MASK, False)
        feas = m1e["joint_feasible"] & np.isfinite(m1e["gc_req_joint"])
        j = int(np.argmin(np.where(feas, m1e["gc_req_joint"], np.inf)))
        ep_rows.append(dict(grid=name, grid_points=int(len(X)), mask_points=int(mr.EMP_MASK.sum()),
                            contains_exact_endpoint=bool(np.any(X == L)),
                            last_mask_log10=float(X[mr.EMP_MASK][-1]),
                            last_mask_nc=float(10.0 ** X[mr.EMP_MASK][-1]),
                            threshold_empcensus_asym=float(m1e["gc_req_joint"][j]),
                            optimum_pbg=float(mr.P_BG_GRID[j]), feasible_pbg_points=int(feas.sum())))
    mr.XD, mr.NC_D, mr.EMP_MASK = orig_XD, orig_NC, orig_mask
    ep_df = pd.DataFrame(ep_rows)
    ep_df["delta_vs_exact"] = ep_df.threshold_empcensus_asym - float(ep_df.loc[ep_df.grid == "exact_endpoint_4002", "threshold_empcensus_asym"].iloc[0])
    ep_df.to_csv(os.path.join(S4, "stage4_census_endpoint.tsv"), sep="\t", index=False, float_format="%.12g")
    exact_thr = float(ep_df.loc[ep_df.grid == "exact_endpoint_4002", "threshold_empcensus_asym"].iloc[0])
    trunc_thr = float(ep_df.loc[ep_df.grid == "truncated_4001", "threshold_empcensus_asym"].iloc[0])
    ep_summary = dict(rows=ep_rows,
        endpoint_nc=1618744682, endpoint_log10=L,
        truncated_grid_last_nc=float(ep_df.loc[ep_df.grid == "truncated_4001", "last_mask_nc"].iloc[0]),
        exact_endpoint_threshold=exact_thr, truncated_threshold=trunc_thr,
        endpoint_minus_truncated=exact_thr - trunc_thr,
        refined_minus_exact=float(ep_df.loc[ep_df.grid == "refined_8002", "threshold_empcensus_asym"].iloc[0]) - exact_thr,
        required_empirical_gap_all_recovered=float(REQUIRED_GC_ASYM - all_hi),
        endpoint_shift_fraction_of_gap=(exact_thr - trunc_thr) / float(REQUIRED_GC_ASYM - all_hi),
        endpoint_explicitly_in_grid=bool(ep_df.loc[ep_df.grid == "exact_endpoint_4002", "contains_exact_endpoint"].iloc[0]),
        endpoint_in_truncated_grid=bool(ep_df.loc[ep_df.grid == "truncated_4001", "contains_exact_endpoint"].iloc[0]),
        endpoint_in_exact_grid=bool(ep_df.loc[ep_df.grid == "exact_endpoint_4002", "contains_exact_endpoint"].iloc[0]),
        endpoint_in_refined_grid=bool(ep_df.loc[ep_df.grid == "refined_8002", "contains_exact_endpoint"].iloc[0]))
    json.dump(ep_summary, open(os.path.join(S4, "stage4_census_endpoint.json"), "w"), indent=2)

    # ---------- 6. Explicit dispositions ----------
    disp = [
        dict(id="T1_coordinate_matching_dual_mask", disposition="resolved_verified_in_stage3",
             finding="Coordinate-only matching recovers 314 unique shared columns in forward Aegotheles (112 both-mask core), and the both-mask intersection eliminates all 37 shared-core>exact-core directions.",
             evidence="analysis/biological_plateau_stage3/stage3_coordinate_overlap_summary.json; analysis/biological_plateau_stage3/stage3_exact_summary.json; validation/checks",
             remaining="Residual unmatched exact-core per-site coordinates remain; see T5."),
        dict(id="T2_benchmark_estimand_spread", disposition="resolved_as_estimand_sensitivity",
             finding=("Four legacy benchmark definitions all give median benchmark/exact ratio 0.3992–0.4125 and matched-below-benchmark in 85–89/89 species; original and replacements are reported separately. Classification of matched-below-benchmark varies in four species (Saimiri etc); Tursiops magnitude varies (231.30 original vs 2.12 frozen) but exact-pair discrepancy remains."),
             evidence="analysis/biological_plateau_stage4/stage4_benchmark_sensitivity.tsv; stage4_benchmark_sensitivity.json",
             remaining="No single legacy benchmark is uniquely privileged; original estimand retained, all alternatives reported."),
        dict(id="T3_sparse_site_set_influence", disposition="scoped_sensitivity_resolved",
             finding=("Coordinate-only sparse subsets broaden GC union from 0.385711–0.458027 to 0.304000–0.843373; extremes occur at support sizes down to 83 bases. Even under the all-recovered envelope required GC ≥0.985355 exceeds the upper bound by ≥0.141982 (representative gap 0.527328); suppression at fixed p_bg=0 remains ≥14.49x (median30.45) vs representative median129.61x. Conclusions are invariant to including/excluding sparse subsets."),
             evidence="analysis/biological_plateau_stage4/stage4_site_set_thresholds.tsv; stage4_site_set_summary.json; stage3_scaled_neutral_summary.json",
             remaining="Sparse-subset weighting policy affects quantitative suppression factor; both envelopes reported."),
        dict(id="T4_census_endpoint_discretization", disposition="resolved_endpoint_included",
             finding=("Exact empirical census endpoint 1,618,744,682 is explicitly included; combo60 permanent g=.014 threshold shifts from 0.988624759 on the truncated 4001 grid to 0.988627583 on the exact 4002 grid (shift 2.824e-6, refined grid identical), negligible relative to empirical gap 0.141982."),
             evidence="analysis/biological_plateau_stage4/stage4_census_endpoint.tsv; stage4_census_endpoint.json",
             remaining="None for tested combo/scenario; grid-resolution sensitivity now documented."),
        dict(id="T5_residual_exact_core_composition", disposition="composition_bounded_per_site_unresolved",
             finding=("Residual exact-core 19,531,263,137 bases (all187) has direct GC0.444633/pi0.011695; 11,924,063,374 matched-outside-joint (177 dirs) and 7,607,199,763 unmatched residual. Unmatched combined GC bounds 0.130176–0.818749 (upper below required 0.985355 by 0.166606); 79 directions covering 4,026,979,042 bases have informative per-direction bounds."),
             evidence="analysis/biological_plateau_stage4/stage4_residual_bounds.tsv; stage4_residual_bounds.json; analysis/biological_plateau_stage3/stage3_residual_summary.json",
             remaining="Per-site identities for 7.61B unmatched residual bases require complete coordinate/mask crosswalk."),
        dict(id="T6_focal_site_composition", disposition="explicitly_nonidentifiable_with_data_requirements",
             finding=("With nonfocal composition unconstrained in [0,1], focal-site GC is only partially identified by [max(0,(E_lo-(1-f))/f), min(1,E_hi/f)] for f<1 (width 1 at small f; equal to the aggregate envelope only at f=1), so aggregate matched-core GC alone does not point-identify focal composition. With the whole-genome nonfocal envelope 0.38631–0.457133, the upper aggregate bound excludes required GC only if f≥0.1197 (representative) or f≥0.7630 (all-recovered)."),
             evidence="analysis/biological_plateau_stage4/stage4_focal_bounds.tsv; stage4_focal_bounds.json",
             remaining="Independent per-site focal copying/dispatching annotation, or independently measured focal fraction plus nonfocal composition, is required."),
    ]
    pd.DataFrame(disp).to_csv(os.path.join(S4, "stage4_dispositions.tsv"), sep="\t", index=False)
    json.dump(disp, open(os.path.join(S4, "stage4_dispositions.json"), "w"), indent=2)
    print(json.dumps({"benchmark": {k: v["median_benchmark_over_exact"] for k, v in benchmark_summary.items()},
                      "site_gap_all": site_summary["gap_all_recovered"], "site_gap_rep": site_summary["gap_representative"],
                      "endpoint_shift": exact_thr - trunc_thr,
                      "residual_upper_below_required": bool(res_rows[0]["upper_below_required"]),
                      "f_min_rep": float((rep_hi - P_lo) / (REQUIRED_GC_ASYM - P_lo)),
                      "f_min_all": float((all_hi - P_lo) / (REQUIRED_GC_ASYM - P_lo))}, indent=2))



if __name__ == "__main__":
    main()
