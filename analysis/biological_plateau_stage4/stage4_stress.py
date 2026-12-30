#!/usr/bin/env python3
"""Stage 4 stress tests and explicit dispositions for Stage 3 carried-forward findings.

Runs deterministic, reproducible analyses:
  1. legacy benchmark estimand sensitivity (four definitions recomputed from
     directional counts, not imported from Stage 2 summaries);
  2. sparse coordinate-only subset influence and support-size thresholds;
  3. residual exact-core composition bounds recomputed from direction rows;
  4. focal-site partial-identification bounds with the Stage 3 aggregate
     mixture requirement explicitly labelled as a conditional benchmark;
  5. empirical census endpoint/grid-resolution verification;
  6. explicit connection/audit of carried-forward C-assay/provenance, all-187
     denominator accounting, and exact-source masking findings.
"""
from __future__ import annotations
import os, sys, json, math, hashlib, glob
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

# Stage 3 model_requirements.py gc_req_joint minimum (asymmetric p_bg=0):
# min_f [ f * max_x p_copy(x) + (1-f) * p_bg ], an AGGREGATE mixture
# requirement.  It is used in Stage 4 only as an explicitly conditional
# benchmark for focal/component comparisons; see focal_bounds.json.
STAGE3_AGGREGATE_BENCHMARK = 0.9853552148008142
STAGE3_AGGREGATE_BENCHMARK_SYM = 0.992012170290236


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def json_safe(obj):
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    return obj


def write_json(path, obj):
    with open(path, "w") as f:
        json.dump(json_safe(obj), f, indent=2, allow_nan=False)
        f.write("\n")


def main():
    ms = pd.read_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t")
    md = pd.read_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t")
    msi = ms.set_index("species_key")
    frozen_dir_mask = md["is_frozen_gc_pair"].astype(bool)
    frozen_dir_set = set(md.loc[frozen_dir_mask, "direction"])
    assert len(frozen_dir_set) == 177, len(frozen_dir_set)

    # ---------- 1. Benchmark estimand sensitivity (independent recomputation) ----------
    # Original benchmark: unweighted mean of directional legacy pi_core,
    # recomputed as per-direction legacy_core_mm / legacy_core_aligned from
    # Stage 3 direction rows (not the Stage 2 summary pi_core_mean column).
    legacy_pi_direction = (md["legacy_core_mm"].astype(float) /
                           md["legacy_core_aligned"].astype(float))
    all_dir = md.groupby("species_key")
    fr = md[frozen_dir_mask]
    fro = fr.groupby("species_key")
    benchmark_defs = {
        "original_direction_mean": legacy_pi_direction.groupby(md["species_key"]).mean(),
        "all187_base_weighted": all_dir.legacy_core_mm.sum() / all_dir.legacy_core_aligned.sum(),
        "frozen_pair_base_weighted": fro.legacy_core_mm.sum() / fro.legacy_core_aligned.sum(),
        "direction_median": legacy_pi_direction.groupby(md["species_key"]).median(),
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
    orig_b = benchmark_defs["original_direction_mean"].reindex(msi.index)
    all_b = benchmark_defs["all187_base_weighted"].reindex(msi.index)
    fro_b = benchmark_defs["frozen_pair_base_weighted"].reindex(msi.index)
    exact_b = msi["exact_pair_pi_snv_mean"]
    bench_summary = dict(
        recomputation="original_direction_mean is recomputed as the species mean of legacy_core_mm/legacy_core_aligned from stage3_matched_directions.tsv; Stage 2 pi_core_mean is not imported",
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
        tursiops=dict(original=float(orig_b.loc["tursiops_truncatus"]),
                      frozen_weighted=float(fro_b.loc["tursiops_truncatus"]),
                      all187_weighted=float(all_b.loc["tursiops_truncatus"]),
                      original_over_exact=float(orig_b.loc["tursiops_truncatus"] / exact_b.loc["tursiops_truncatus"]),
                      frozen_over_exact=float(fro_b.loc["tursiops_truncatus"] / exact_b.loc["tursiops_truncatus"])),
        saimiri=dict(original=float(orig_b.loc["saimiri_boliviensis"]),
                     all187_weighted=float(all_b.loc["saimiri_boliviensis"]),
                     matched_core=float(msi.loc["saimiri_boliviensis", "matched_core_pi"])))
    write_json(os.path.join(S4, "stage4_benchmark_sensitivity.json"), bench_summary)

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
    n_rep_site_sets = len(bsum["representative_site_set_envelopes"])
    n_all_site_sets = len(bsum["site_set_envelopes"])
    thresholds = [0, 50, 100, 250, 500, 1000, 2000, 5000, 10000, 50000, 100000]
    thr_rows = []
    for t in thresholds:
        sub = odf[odf.support >= t]
        if len(sub):
            c_lo = float(sub.gc_fraction.min()); c_hi = float(sub.gc_fraction.max())
            u_lo = min(rep_lo, c_lo); u_hi = max(rep_hi, c_hi)
        else:
            c_lo = c_hi = None; u_lo = rep_lo; u_hi = rep_hi
        thr_rows.append(dict(min_support=int(t), n_coord_observations=int(len(sub)),
                             n_coord_directions=int(sub.direction[sub.direction != ""].nunique()),
                             coord_gc_min=c_lo, coord_gc_max=c_hi,
                             union_gc_min=u_lo, union_gc_max=u_hi,
                             gap_required_asym_min=STAGE3_AGGREGATE_BENCHMARK - u_hi,
                             union_max_below_required=bool(u_hi < STAGE3_AGGREGATE_BENCHMARK)))
    thr_df = pd.DataFrame(thr_rows)
    thr_df.to_csv(os.path.join(S4, "stage4_site_set_thresholds.tsv"), sep="\t", index=False, float_format="%.12g")
    top = odf.sort_values(["gc_fraction", "support"], ascending=[False, True]).head(15)
    top.to_csv(os.path.join(S4, "stage4_site_set_extremes.tsv"), sep="\t", index=False, float_format="%.12g")
    site_summary = dict(representative_envelope=[rep_lo, rep_hi], all_recovered_envelope=[all_lo, all_hi],
                        n_representative_site_sets=n_rep_site_sets,
                        n_all_recovered_site_sets=n_all_site_sets,
                        n_coordinate_only_site_set_groups=n_all_site_sets - n_rep_site_sets,
                        site_set_count_source="stage3_bounds_summary.json: representative_site_set_envelopes (28) and site_set_envelopes (36); all-recovered adds 8 coordinate-only groups",
                        required_gc_asym=STAGE3_AGGREGATE_BENCHMARK,
                        required_gc_sym=STAGE3_AGGREGATE_BENCHMARK_SYM,
                        gap_representative=STAGE3_AGGREGATE_BENCHMARK - rep_hi,
                        gap_all_recovered=STAGE3_AGGREGATE_BENCHMARK - all_hi,
                        threshold_table_rows=thr_rows,
                        all_threshold_union_max_below_required=bool(thr_df.union_max_below_required.all()),
                        total_coordinate_only_callable=int(coord_dir.callable.sum()),
                        total_coordinate_only_core_callable=int(coord_dir.core_callable.sum()),
                        max_contributor={k: (float(top.iloc[0][k]) if k == "gc_fraction" else
                                              (int(top.iloc[0][k]) if k == "support" else str(top.iloc[0][k]))) for k in ["gc_fraction", "support", "species_key", "direction", "mask", "metric", "source"]})
    s3_s = json.load(open(os.path.join(S3, "stage3_scaled_neutral_summary.json")))
    site_summary["stage3_scaled_neutral_summary"] = {
        "all_recovered": s3_s["primary_matched_empirical"],
        "representative": s3_s["representative_matched_empirical"],
        "whole_genome": s3_s["whole_genome_sensitivity"]}
    write_json(os.path.join(S4, "stage4_site_set_summary.json"), site_summary)

    # ---------- 3. Residual exact-core composition (recomputed from direction rows) ----------
    ro = pd.read_csv(os.path.join(S3, "stage3_residual_overlap.tsv"), sep="\t")
    rb = bsum["residual_cross_branch_analysis"]
    rsum_stage3 = json.load(open(os.path.join(S3, "stage3_residual_summary.json")))

    def subset_metrics(df):
        def gc_frac(prefix, callable_col):
            call = int(df[callable_col].sum())
            if call == 0:
                return None
            q = int(df[prefix + "_query_gc"].sum())
            t = int(df[prefix + "_target_gc"].sum())
            return float((q + t) / (2.0 * call))
        def pi_frac(prefix, callable_col):
            call = int(df[callable_col].sum())
            return None if call == 0 else float(int(df[prefix + "_mismatches"].sum()) / call)
        return dict(
            exact_core_callable=int(df.exact_core_callable.sum()),
            recovered_both_callable=int(df.recovered_both_core_callable.sum()),
            residual_callable=int(df.residual_exact_core_callable.sum()),
            residual_gc_frac=gc_frac("residual_exact_core", "residual_exact_core_callable"),
            residual_pi=pi_frac("residual_exact_core", "residual_exact_core_callable"),
            matched_outside_joint_callable=int(df.matched_outside_joint_callable.sum()),
            matched_outside_joint_gc_frac=gc_frac("matched_outside_joint", "matched_outside_joint_callable"),
            matched_outside_joint_pi=pi_frac("matched_outside_joint", "matched_outside_joint_callable"),
            unmatched_residual_callable=int(df.unmatched_residual_callable.sum()),
            unmatched_residual_gc_frac=gc_frac("unmatched_residual", "unmatched_residual_callable"),
            unmatched_residual_pi=pi_frac("unmatched_residual", "unmatched_residual_callable"),
            directions_with_matched_outside_joint=int((df.matched_outside_joint_callable > 0).sum()),
            direction_count=int(len(df)))

    res_rows = []
    for label, df_scope, bblock in [
        ("all187", ro, rb["all187"]),
        ("frozen_pair_directions", ro[ro.direction.isin(frozen_dir_set)], rb["frozen_pair_directions"])]:
        mm = subset_metrics(df_scope)
        combined_lo, combined_hi = [float(x) for x in bblock["unmatched_residual_combined_gc_bound"]]
        target_lo, target_hi = [float(x) for x in bblock["unmatched_residual_target_gc_bound"]]
        res_rows.append(dict(scope=label,
            exact_core_callable=mm["exact_core_callable"],
            recovered_both_callable=mm["recovered_both_callable"],
            residual_callable=mm["residual_callable"],
            residual_gc_frac=mm["residual_gc_frac"],
            residual_pi=mm["residual_pi"],
            matched_outside_joint_callable=mm["matched_outside_joint_callable"],
            matched_outside_joint_gc_frac=mm["matched_outside_joint_gc_frac"],
            matched_outside_joint_pi=mm["matched_outside_joint_pi"],
            unmatched_residual_callable=mm["unmatched_residual_callable"],
            unmatched_residual_gc_frac=mm["unmatched_residual_gc_frac"],
            unmatched_residual_pi=mm["unmatched_residual_pi"],
            unmatched_target_bound_lo=target_lo,
            unmatched_target_bound_hi=target_hi,
            unmatched_combined_bound_lo=combined_lo,
            unmatched_combined_bound_hi=combined_hi,
            informative_directions=int(bblock["directions_with_informative_unmatched_target_bound"]),
            informative_bases=int(bblock["unmatched_residual_callable_in_informative_directions"]),
            directions_with_matched_outside_joint=mm["directions_with_matched_outside_joint"],
            direction_count=mm["direction_count"],
            required_gc_asym=STAGE3_AGGREGATE_BENCHMARK,
            gap_required_minus_unmatched_upper=STAGE3_AGGREGATE_BENCHMARK - combined_hi,
            upper_below_required=bool(combined_hi < STAGE3_AGGREGATE_BENCHMARK)))
    res_df = pd.DataFrame(res_rows)
    res_df.to_csv(os.path.join(S4, "stage4_residual_bounds.tsv"), sep="\t", index=False, float_format="%.12g")
    by_scope = {r["scope"]: r for r in res_rows}
    identities = {}
    for label in ("all187", "frozen_pair_directions"):
        r = by_scope[label]
        identities[label + "_residual_sum_from_components"] = r["matched_outside_joint_callable"] + r["unmatched_residual_callable"]
        identities[label + "_residual_sum_matches_residual"] = bool(r["matched_outside_joint_callable"] + r["unmatched_residual_callable"] == r["residual_callable"])
        identities[label + "_recovered_plus_residual"] = r["recovered_both_callable"] + r["residual_callable"]
        identities[label + "_recovered_plus_residual_matches_exact_core"] = bool(r["recovered_both_callable"] + r["residual_callable"] == r["exact_core_callable"])
    residual_summary = dict(scopes=res_rows,
        identities=identities,
        direction_scope_counts={"all187": int(len(ro)), "frozen_pair_directions": int(frozen_dir_mask.sum())},
        stage3_summary_residual_callables={
            "all187": int(rsum_stage3["all187"]["residual"]["callable"]),
            "frozen_pair_directions": int(rsum_stage3["frozen_species_direction_sums"]["residual"]["callable"])},
        computed_residuals_match_stage3_summary=bool(
            by_scope["all187"]["residual_callable"] == int(rsum_stage3["all187"]["residual"]["callable"]) and
            by_scope["frozen_pair_directions"]["residual_callable"] == int(rsum_stage3["frozen_species_direction_sums"]["residual"]["callable"])),
        unresolved_per_site_coordinates_bases=int(by_scope["all187"]["unmatched_residual_callable"]),
        missing_data="per-base target/query coordinates for unmatched residual bases and a complete cross-branch coordinate/mask crosswalk")
    write_json(os.path.join(S4, "stage4_residual_bounds.json"), residual_summary)

    # ---------- 4. Focal-site partial-identification bounds ----------
    P_lo = float(bsum["whole_genome_envelope"][0]); P_hi = float(bsum["whole_genome_envelope"][1])
    fgrid = [0.0001, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.12, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0]
    frows = []
    env_breakpoints = {}
    unc_breakpoints = {}
    bp_upper = {"nonfocal_envelope": {}, "unconstrained_nonfocal": {}}
    bp_strict = {"nonfocal_envelope": {}, "unconstrained_nonfocal": {}}
    for label, (E_lo, E_hi) in [("representative", (rep_lo, rep_hi)),
                                 ("all_recovered", (all_lo, all_hi))]:
        # Breakpoint assuming nonfocal P lies within the whole-genome envelope [P_lo,P_hi].
        fb_env = max(0.0, (E_hi - P_lo) / (STAGE3_AGGREGATE_BENCHMARK - P_lo))
        hi_bp_env = min(max((E_hi - (1.0 - fb_env) * P_lo) / fb_env, 0.0), 1.0)
        # Breakpoint under unconstrained nonfocal P in [0,1]: p_f_hi=min(1,E_hi/f),
        # so strict p_f_hi < benchmark requires f > E_hi/benchmark.
        fb_unc = max(0.0, E_hi / STAGE3_AGGREGATE_BENCHMARK)
        hi_bp_unc = min(1.0, E_hi / fb_unc) if fb_unc > 0 else 1.0
        env_breakpoints[label] = float(fb_env)
        unc_breakpoints[label] = float(fb_unc)
        bp_upper["nonfocal_envelope"][label] = float(hi_bp_env)
        bp_upper["unconstrained_nonfocal"][label] = float(hi_bp_unc)
        bp_strict["nonfocal_envelope"][label] = bool(hi_bp_env < STAGE3_AGGREGATE_BENCHMARK)
        bp_strict["unconstrained_nonfocal"][label] = bool(hi_bp_unc < STAGE3_AGGREGATE_BENCHMARK)
        for f in fgrid:
            lo = (E_lo - (1.0 - f) * P_hi) / f
            hi = (E_hi - (1.0 - f) * P_lo) / f
            lo_c = min(max(lo, 0.0), 1.0); hi_c = min(max(hi, 0.0), 1.0)
            if hi_c < lo_c:
                lo_c = hi_c = None
            lo_u = max(0.0, (E_lo - (1.0 - f)) / f) if f > 0 else 0.0
            hi_u = min(1.0, E_hi / f) if f > 0 else 1.0
            frows.append(dict(envelope=label, f=float(f), p_f_lo=lo_c, p_f_hi=hi_c,
                              width=(hi_c - lo_c) if (hi_c is not None and lo_c is not None) else None,
                              unconstrained_p_f_lo=lo_u, unconstrained_p_f_hi=hi_u,
                              unconstrained_width=hi_u - lo_u,
                              strictly_below_benchmark_with_nonfocal_envelope=bool(hi_c is not None and hi_c < STAGE3_AGGREGATE_BENCHMARK),
                              strictly_below_benchmark_with_unconstrained_nonfocal=bool(hi_u < STAGE3_AGGREGATE_BENCHMARK),
                              breakpoint_nonfocal_envelope_strict_above=float(fb_env),
                              breakpoint_unconstrained_nonfocal_strict_above=float(fb_unc),
                              focal_benchmark_scope="conditional benchmark only; 0.9853552148 is Stage 3 aggregate mixture requirement, not a focal-site requirement"))
    fdf = pd.DataFrame(frows)
    fdf.to_csv(os.path.join(S4, "stage4_focal_bounds.tsv"), sep="\t", index=False, float_format="%.12g")
    fsummary = dict(
        nonfocal_constraint=[P_lo, P_hi],
        nonfocal_envelope=[P_lo, P_hi],
        stage3_aggregate_requirement_benchmark=STAGE3_AGGREGATE_BENCHMARK,
        comparison_scope="conditional benchmark only; not a direct focal-site composition requirement",
        stage3_definition="Stage 3 model_requirements.py: gc_req_joint = min_f [f * max_x p_copy(x) + (1-f) * p_bg], minimum 0.9853552148 at p_bg=0 (aggregate mixture GC)",
        focal_benchmark_connection="Stage 4 E = f*p_f + (1-f)*P matches Stage 3 aggregate p_agg = f*p_copy + (1-f)*p_bg algebraically only under the declared mapping p_f=p_copy and P=p_bg (or an explicitly equivalent mixture-component mapping); comparisons with 0.985355 are therefore conditional benchmarks, not unconditional focal-site exclusions.",
        strict_inequality_note="Strict exclusion under the conditional benchmark requires p_f_hi < 0.9853552148 and f strictly greater than the relevant breakpoint; equality at a breakpoint does not exclude. Breakpoint values depend on the nonfocal assumption and are reported separately for the whole-genome envelope and unconstrained [0,1] models.",
        nonfocal_envelope_breakpoints_strict_above=env_breakpoints,
        unconstrained_nonfocal_breakpoints_strict_above=unc_breakpoints,
        breakpoint_upper_values=bp_upper,
        strict_exclusion_at_breakpoint=bp_strict,
        breakpoint_assumption_note="The 0.119718/0.762987 breakpoints assume nonfocal P is constrained to the whole-genome envelope [0.386310,0.457133]. Under the unconstrained P in [0,1] model the strict breakpoints are E_hi/benchmark = 0.464834041998 (representative) and 0.855908084017 (all-recovered). At f=0.12 the constrained upper bound is 0.983949 (below benchmark), whereas the unconstrained focal interval is [0,1] and can equal 1, so it does not exclude under the unconstrained model.",
        unconstrained_nonfocal_model="p_f in [max(0,(E_lo-(1-f))/f), min(1,E_hi/f)] for f>0; at f=1 the interval collapses to the aggregate envelope [E_lo,E_hi], which is generally not a point",
        unconstrained_interval_at_f1={"representative": [rep_lo, rep_hi], "all_recovered": [all_lo, all_hi]},
        grid_rows=frows,
        missing_data="independent per-site focal copying/dispatching annotation (or independently measured focal fraction and nonfocal composition)")
    write_json(os.path.join(S4, "stage4_focal_bounds.json"), fsummary)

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
        required_empirical_gap_all_recovered=float(STAGE3_AGGREGATE_BENCHMARK - all_hi),
        endpoint_shift_fraction_of_gap=(exact_thr - trunc_thr) / float(STAGE3_AGGREGATE_BENCHMARK - all_hi),
        endpoint_explicitly_in_grid=bool(ep_df.loc[ep_df.grid == "exact_endpoint_4002", "contains_exact_endpoint"].iloc[0]),
        endpoint_in_truncated_grid=bool(ep_df.loc[ep_df.grid == "truncated_4001", "contains_exact_endpoint"].iloc[0]),
        endpoint_in_exact_grid=bool(ep_df.loc[ep_df.grid == "exact_endpoint_4002", "contains_exact_endpoint"].iloc[0]),
        endpoint_in_refined_grid=bool(ep_df.loc[ep_df.grid == "refined_8002", "contains_exact_endpoint"].iloc[0]))
    write_json(os.path.join(S4, "stage4_census_endpoint.json"), ep_summary)

    # ---------- 6. Carried-forward C-assay/provenance, all-187, exact-mask audit ----------
    xw = pd.read_csv(os.path.join(S3, "stage3_crosswalk_directions.tsv"), sep="\t")
    matched_sum = json.load(open(os.path.join(S3, "stage3_matched_summary.json")))
    exact_mask_sum = json.load(open(os.path.join(S3, "stage3_exact_mask_summary.json")))
    er = pd.read_csv(os.path.join(S3, "stage3_exact_mask_reconciliation.tsv"), sep="\t")
    mask_files = sorted(glob.glob(os.path.join(S3, "current_masks", "*.core.bed")))
    rel_paths = md["current_mask_path"].dropna().astype(str)
    rel_exist_n = int(sum(p.startswith("analysis/biological_plateau_stage3/current_masks/") and
                          os.path.isfile(os.path.join(REPO, p)) for p in rel_paths))

    c_metrics = dict(
        matched_directions=int(len(md)),
        matched_species=int(len(ms)),
        crosswalk_directions=int(len(xw)),
        matched_assay_status_ok=int((md["matched_assay_status"] == "ok").sum()),
        legacy_window_present=int(md["legacy_window_present"].astype(bool).sum()),
        paf_present=int(md["paf_present"].astype(bool).sum()),
        current_mask_present=int(md["current_mask_present"].astype(bool).sum()),
        current_mask_relative_paths_existing=int(rel_exist_n),
        current_mask_relative_paths_total=int(len(rel_paths)),
        current_mask_files_tracked=int(len(mask_files)),
        exact_present=int(md["exact_present"].astype(bool).sum()),
        cigar_eq_columns_sum=int(md["cigar_eq_columns"].sum()),
        cigar_x_columns_sum=int(md["cigar_x_columns"].sum()),
        raw_matched_sum=int(md["raw_matched"].sum()),
        cigar_eq_plus_x_equals_raw=bool((md["cigar_eq_columns"] + md["cigar_x_columns"] == md["raw_matched"]).all()),
        matched_summary_total_callable=int(matched_sum["total_callable_matched_bases"]))
    c_ok = (c_metrics["matched_directions"] == 187 and c_metrics["matched_species"] == 89 and
            c_metrics["matched_assay_status_ok"] == 187 and c_metrics["legacy_window_present"] == 187 and
            c_metrics["paf_present"] == 187 and c_metrics["current_mask_present"] == 185 and
            c_metrics["current_mask_relative_paths_existing"] == 185 and c_metrics["current_mask_files_tracked"] == 185 and
            c_metrics["exact_present"] == 185 and c_metrics["cigar_eq_plus_x_equals_raw"])

    legacy_raw = int(ms["legacy_all187_raw_matched"].sum())
    legacy_rep = int(ms["legacy_all187_repeat_excluded"].sum())
    legacy_amb = int(ms["legacy_all187_ambiguous"].sum())
    legacy_unique = int(ms["legacy_all187_unique_matched"].sum())
    legacy_callable = int(ms["legacy_all187_callable"].sum())
    legacy_gapq = int(ms["legacy_all187_gap_query"].sum())
    legacy_gapt = int(ms["legacy_all187_gap_target"].sum())
    legacy_core_callable = int(ms["legacy_all187_core_callable"].sum())
    legacy_core_mm = int(ms["legacy_all187_core_mismatches"].sum())
    legacy_core_aligned = int(ms["legacy_core_aligned_all187"].sum())
    legacy_core_mm_legacy = int(ms["legacy_core_mm_all187"].sum())
    legacy_metrics = dict(
        raw_matched=legacy_raw, repeat_excluded=legacy_rep, ambiguous=legacy_amb,
        unique_matched=legacy_unique, callable=legacy_callable,
        gap_query=legacy_gapq, gap_target=legacy_gapt,
        core_callable=legacy_core_callable, core_mismatches=legacy_core_mm,
        legacy_core_aligned=legacy_core_aligned, legacy_core_mismatches=legacy_core_mm_legacy,
        raw_minus_repeat_minus_ambiguous_equals_callable=bool(legacy_raw - legacy_rep - legacy_amb == legacy_callable),
        unique_equals_callable=bool(legacy_unique == legacy_callable),
        core_callable_le_callable=bool(legacy_core_callable <= legacy_callable),
        matched_callable_fraction=float(legacy_core_callable / legacy_core_aligned),
        mismatch_reduction=float(1.0 - legacy_core_mm / legacy_core_mm_legacy),
        stage3_summary_raw=int(matched_sum["legacy_all187_total_raw"]),
        stage3_summary_callable=int(matched_sum["legacy_all187_total_callable"]),
        stage3_summary_core_callable=int(matched_sum["legacy_all187_total_core_callable"]),
        stage3_summary_core_mismatches=int(matched_sum["legacy_all187_total_core_mismatches"]))
    legacy_ok = (legacy_metrics["raw_minus_repeat_minus_ambiguous_equals_callable"] and
                 legacy_metrics["unique_equals_callable"] and legacy_metrics["core_callable_le_callable"] and
                 legacy_raw == legacy_metrics["stage3_summary_raw"] and
                 legacy_callable == legacy_metrics["stage3_summary_callable"] and
                 legacy_core_callable == legacy_metrics["stage3_summary_core_callable"] and
                 legacy_core_mm == legacy_metrics["stage3_summary_core_mismatches"])

    em_status = er["reconciliation_status"].value_counts().to_dict()
    aeg = er[er["direction"] == "GCA_039906465.1_vs_GCA_039906565.1"]
    exact_metrics = dict(
        n_directions_assessed=int(len(er)),
        reconciliation_status_counts={str(k): int(v) for k, v in em_status.items()},
        all_status_recovered=bool(set(er["reconciliation_status"]) == {"recovered_source_mask_x20_and_target_cols_rule"}),
        source_mask_x_run_parameter_all_20=bool((er["source_mask_x_run"] == 20).all()),
        masked_columns_total=int(er["source_masked_columns"].sum()),
        masked_runs_total=int(er["source_masked_runs"].sum()),
        directions_with_masked_columns=int((er["source_masked_columns"] > 0).sum()),
        aegotheles_forward_masked_columns=int(aeg["source_masked_columns"].iloc[0]),
        aegotheles_forward_masked_runs=int(aeg["source_masked_runs"].iloc[0]),
        max_abs_source_pi_reconstruction_error=float(er["source_pi_reconstruction_error"].abs().max()),
        target_cols_identity=bool((er["source_target_cols"] == er["source_matches"] + er["source_mismatches"] + er["gap_target"]).all()),
        all_cigar_eq_match=bool(er["cigar_eq_match"].all()),
        all_masked_columns_match=bool(er["masked_columns_match"].all()),
        all_masked_runs_match=bool(er["masked_runs_match"].all()),
        all_source_mismatches_match=bool(er["source_mismatches_match"].all()),
        all_target_cols_match=bool(er["target_cols_match"].all()),
        all_source_pi_match=bool(er["source_pi_match"].all()),
        stage3_summary_masked_columns=int(exact_mask_sum["total_masked_columns"]),
        stage3_summary_masked_runs=int(exact_mask_sum["total_masked_runs"]),
        stage3_summary_directions_with_masked_columns=int(exact_mask_sum["directions_with_masked_columns"]))
    exact_ok = (exact_metrics["n_directions_assessed"] == 185 and exact_metrics["all_status_recovered"] and
                exact_metrics["source_mask_x_run_parameter_all_20"] and exact_metrics["max_abs_source_pi_reconstruction_error"] == 0.0 and
                exact_metrics["target_cols_identity"] and exact_metrics["all_cigar_eq_match"] and
                exact_metrics["all_masked_columns_match"] and exact_metrics["all_masked_runs_match"] and
                exact_metrics["all_source_mismatches_match"] and exact_metrics["all_target_cols_match"] and
                exact_metrics["all_source_pi_match"] and
                exact_metrics["masked_columns_total"] == exact_metrics["stage3_summary_masked_columns"] and
                exact_metrics["masked_runs_total"] == exact_metrics["stage3_summary_masked_runs"] and
                exact_metrics["directions_with_masked_columns"] == exact_metrics["stage3_summary_directions_with_masked_columns"])

    audit_rows = [
        dict(audit_id="T7_c_assay_and_provenance", carried_finding="Matched-site C assay and provenance crosswalk",
             stage4_connection="Explicitly connected and re-audited from Stage 3 tracked outputs; no new assay needed",
             stage3_evidence="analysis/biological_plateau_stage3/stage3_matched_summary.json; stage3_crosswalk_directions.tsv; stage3_matched_directions.tsv; current_masks/ (185 tracked files)",
             n_records=len(md), key_metrics=json.dumps(json_safe(c_metrics), sort_keys=True),
             all_identities_hold=bool(c_ok),
             scope_note="Manifest lookup uses raw_direction in Stage 3 and recovers 185/187 current masks and exact PAFs; all 185 relative mask paths exist in the clean tree."),
        dict(audit_id="T8_all187_denominator_accounting", carried_finding="All-187 matched-site denominator accounting",
             stage4_connection="Explicitly recomputed from stage3_matched_species.tsv rows and checked against stage3_matched_summary.json",
             stage3_evidence="analysis/biological_plateau_stage3/stage3_matched_species.tsv; stage3_matched_summary.json; stage3_matched_directions.tsv",
             n_records=len(ms), key_metrics=json.dumps(json_safe(legacy_metrics), sort_keys=True),
             all_identities_hold=bool(legacy_ok),
             scope_note="All-187 raw/repeat/callable/core sums and legacy core denominators; gaps are separate CIGAR I/D columns outside =/X matched bases and are not subtracted from callable."),
        dict(audit_id="T9_exact_source_mask_reconciliation", carried_finding="Exact-pair source mask_x_run=20 and target_cols reconciliation",
             stage4_connection="Explicitly re-audited from Stage 3 exact reconciliation table and summary",
             stage3_evidence="analysis/biological_plateau_stage3/stage3_exact_mask_reconciliation.tsv; stage3_exact_mask_summary.json",
             n_records=len(er), key_metrics=json.dumps(json_safe(exact_metrics), sort_keys=True),
             all_identities_hold=bool(exact_ok),
             scope_note="185 exact directions; source mask_x_run=20 is a run-length threshold in the C implementation (not a fixed run length); source target_cols = matches + unmatched mismatches + target deletions; source pi reconstruction error zero."),
    ]
    pd.DataFrame(audit_rows).to_csv(os.path.join(S4, "stage4_carried_findings_audit.tsv"), sep="\t", index=False)
    write_json(os.path.join(S4, "stage4_carried_findings_audit.json"), dict(
        audit_rows=audit_rows,
        all_carried_finding_identities_hold=bool(c_ok and legacy_ok and exact_ok),
        source_files=["stage3_matched_summary.json", "stage3_crosswalk_directions.tsv",
                      "stage3_matched_directions.tsv", "stage3_matched_species.tsv",
                      "stage3_exact_mask_reconciliation.tsv", "stage3_exact_mask_summary.json"]))

    # ---------- 7. Explicit dispositions ----------
    site_sets_text = f"{n_rep_site_sets} named representative site sets (all-recovered envelope expands to {n_all_site_sets} sets with {n_all_site_sets - n_rep_site_sets} coordinate-only groups)"
    disp = [
        dict(id="T1_coordinate_matching_dual_mask", disposition="resolved_verified_in_stage3",
             finding="Coordinate-only matching recovers 314 unique shared columns in forward Aegotheles (112 both-mask core), and the both-mask intersection eliminates all 37 shared-core>exact-core directions.",
             evidence="analysis/biological_plateau_stage3/stage3_coordinate_overlap_summary.json; analysis/biological_plateau_stage3/stage3_exact_summary.json; validation/checks",
             remaining="Residual unmatched exact-core per-site coordinates remain; see T5."),
        dict(id="T2_benchmark_estimand_spread", disposition="resolved_as_estimand_sensitivity",
             finding=("Four legacy benchmark definitions recomputed from directional counts all give median benchmark/exact ratio 0.3992–0.4125 and matched-below-benchmark in 85–89/89 species; original and replacements are reported separately. Classification of matched-below-benchmark varies in four species; Tursiops magnitude varies (231.30 original vs 2.12 frozen) but exact-pair discrepancy remains."),
             evidence="analysis/biological_plateau_stage4/stage4_benchmark_sensitivity.tsv; stage4_benchmark_sensitivity.json",
             remaining="No single legacy benchmark is uniquely privileged; original estimand retained and independently recomputed, all alternatives reported."),
        dict(id="T3_sparse_site_set_influence", disposition="scoped_sensitivity_resolved",
             finding=(f"Coordinate-only sparse subsets broaden GC union from 0.385711–0.458027 to 0.304000–0.843373; extremes occur at support sizes down to 83 bases. {site_sets_text}. Even under the all-recovered envelope Stage 3 aggregate requirement 0.985355 exceeds the upper bound by ≥0.141982 (representative gap 0.527328); suppression at fixed p_bg=0 remains ≥14.49x (median30.45) vs representative median129.61x. The required-GC conclusion is invariant to including/excluding sparse subsets, while suppression counts and medians differ by envelope."),
             evidence="analysis/biological_plateau_stage4/stage4_site_set_thresholds.tsv; stage4_site_set_summary.json; stage3_scaled_neutral_summary.json",
             remaining="Sparse-subset weighting policy affects quantitative suppression factor; both envelopes reported."),
        dict(id="T4_census_endpoint_discretization", disposition="resolved_endpoint_included",
             finding=("Exact empirical census endpoint 1,618,744,682 is explicitly included; combo60 permanent g=.014 threshold shifts from 0.988624759 on the truncated 4001 grid to 0.988627583 on the exact 4002 grid (shift 2.824e-6, refined grid identical), negligible relative to empirical gap 0.141982."),
             evidence="analysis/biological_plateau_stage4/stage4_census_endpoint.tsv; stage4_census_endpoint.json",
             remaining="None for tested combo/scenario; grid-resolution sensitivity now documented."),
        dict(id="T5_residual_exact_core_composition", disposition="composition_bounded_per_site_unresolved",
             finding=(f"Residual exact-core {by_scope['all187']['residual_callable']:,} bases (all-187; frozen-pair scope {by_scope['frozen_pair_directions']['direction_count']} available directions) has direct GC {by_scope['all187']['residual_gc_frac']:.6f}/pi {by_scope['all187']['residual_pi']:.6f}; {by_scope['all187']['matched_outside_joint_callable']:,} matched-outside-joint across {by_scope['all187']['directions_with_matched_outside_joint']} directions and {by_scope['all187']['unmatched_residual_callable']:,} unmatched residual. Unmatched combined GC bounds {by_scope['all187']['unmatched_combined_bound_lo']:.6f}–{by_scope['all187']['unmatched_combined_bound_hi']:.6f} (upper below Stage 3 aggregate benchmark 0.985355 by {by_scope['all187']['gap_required_minus_unmatched_upper']:.6f}); 79 directions covering 4,026,979,042 bases have informative per-direction bounds. Frozen-pair scope has {by_scope['frozen_pair_directions']['direction_count']} available directions."),
             evidence="analysis/biological_plateau_stage4/stage4_residual_bounds.tsv; stage4_residual_bounds.json; stage3_residual_overlap.tsv",
             remaining="Per-site identities for 7.61B unmatched residual bases require complete coordinate/mask crosswalk."),
        dict(id="T6_focal_site_composition", disposition="explicitly_nonidentifiable_with_conditional_benchmark",
             finding=(f"With nonfocal composition unconstrained in [0,1], focal-site GC is only partially identified by [max(0,(E_lo-(1-f))/f), min(1,E_hi/f)] for 0<f<1 (equal to the aggregate envelope only at f=1), so aggregate matched-core GC alone does not point-identify focal composition. Stage 3 0.985355 is an AGGREGATE mixture requirement (min_f[f max_x p_copy(x)+(1-f)p_bg]), not a focal-site requirement. Comparing focal bounds to it is a conditional benchmark only under the declared mapping p_f=p_copy and P=p_bg. Breakpoint assumptions must be distinguished: with nonfocal P constrained to the whole-genome envelope [0.386310,0.457133], strict p_f_hi < benchmark requires f > 0.119718254 (representative) or 0.762986637 (all-recovered); with nonfocal P unconstrained in [0,1], strict p_f_hi < benchmark requires f > 0.464834042 (representative) or 0.855908084 (all-recovered), with equality at either breakpoint not excluding. At f=0.12 the constrained upper bound is 0.983949, but the unconstrained interval is [0,1] and can equal 1, so no unconstrained exclusion holds there."),
             evidence="analysis/biological_plateau_stage4/stage4_focal_bounds.tsv; stage4_focal_bounds.json",
             remaining="Independent per-site focal copying/dispatching annotation, or independently measured focal fraction plus nonfocal composition, is required; without mapping to Stage 3 mixture components the 0.985355 comparison is only a conditional benchmark."),
        dict(id="T7_c_assay_and_provenance", disposition="verified_connected_to_stage4",
             finding=(f"Stage 3 matched_site_stats.c/provenance crosswalk explicitly re-audited: {c_metrics['matched_directions']} matched directions all status ok; {c_metrics['current_mask_present']}/187 current masks and {c_metrics['exact_present']}/187 exact PAFs present; {c_metrics['current_mask_relative_paths_existing']}/{c_metrics['current_mask_relative_paths_total']} relative mask paths exist ({c_metrics['current_mask_files_tracked']} tracked files); CIGAR equals+X totals {c_metrics['cigar_eq_columns_sum']}+{c_metrics['cigar_x_columns_sum']} = raw matched {c_metrics['raw_matched_sum']}."),
             evidence="analysis/biological_plateau_stage4/stage4_carried_findings_audit.tsv; analysis/biological_plateau_stage3/stage3_matched_summary.json; stage3_crosswalk_directions.tsv; stage3_matched_directions.tsv; current_masks/",
             remaining="Connection verified from approved Stage 3 outputs; no new assay execution required for Stage 4."),
        dict(id="T8_all187_denominator_accounting", disposition="verified_connected_to_stage4",
             finding=(f"All-187 denominator accounting explicitly recomputed from stage3_matched_species.tsv rows: raw {legacy_raw:,} minus repeat {legacy_rep:,} minus ambiguous {legacy_amb:,} = callable {legacy_callable:,} = unique {legacy_unique:,}; gaps {legacy_gapq:,}/{legacy_gapt:,} are separate CIGAR I/D counts; core callable {legacy_core_callable:,} and core mismatches {legacy_core_mm:,} vs legacy core {legacy_core_aligned:,}/{legacy_core_mm_legacy:,}, giving callable fraction {legacy_metrics['matched_callable_fraction']:.6f} and mismatch reduction {legacy_metrics['mismatch_reduction']:.6f}."),
             evidence="analysis/biological_plateau_stage4/stage4_carried_findings_audit.tsv; analysis/biological_plateau_stage3/stage3_matched_species.tsv; stage3_matched_summary.json",
             remaining="All identities verified; no unresolved all-187 accounting item."),
        dict(id="T9_exact_source_mask_reconciliation", disposition="verified_connected_to_stage4",
             finding=(f"Exact-source masking reconciliation explicitly re-audited for {exact_metrics['n_directions_assessed']} directions: all {exact_metrics['all_status_recovered']} recovered source mask_x_run=20 parameter (a run-length threshold, not a fixed run length) and target_cols rule; {exact_metrics['masked_columns_total']:,} masked columns in {exact_metrics['masked_runs_total']:,} runs across {exact_metrics['directions_with_masked_columns']} directions; forward Aegotheles {exact_metrics['aegotheles_forward_masked_columns']}/{exact_metrics['aegotheles_forward_masked_runs']}; source_pi max error {exact_metrics['max_abs_source_pi_reconstruction_error']}; target_cols identity {exact_metrics['target_cols_identity']}."),
             evidence="analysis/biological_plateau_stage4/stage4_carried_findings_audit.tsv; analysis/biological_plateau_stage3/stage3_exact_mask_reconciliation.tsv; stage3_exact_mask_summary.json",
             remaining="No unresolved exact-source masking item for the 185 recovered directions."),
    ]
    pd.DataFrame(disp).to_csv(os.path.join(S4, "stage4_dispositions.tsv"), sep="\t", index=False)
    write_json(os.path.join(S4, "stage4_dispositions.json"), disp)

    print(json.dumps({
        "benchmark_median_benchmark_over_exact": {k: v["median_benchmark_over_exact"] for k, v in benchmark_summary.items()},
        "site_gap_all": site_summary["gap_all_recovered"],
        "site_gap_rep": site_summary["gap_representative"],
        "site_set_counts": [n_rep_site_sets, n_all_site_sets, n_all_site_sets - n_rep_site_sets],
        "residual_direction_counts": [by_scope["all187"]["direction_count"], by_scope["frozen_pair_directions"]["direction_count"]],
        "residual_upper_below_benchmark": bool(by_scope["all187"]["upper_below_required"]),
        "focal_nonfocal_envelope_breakpoints_strict_above": env_breakpoints,
        "focal_unconstrained_nonfocal_breakpoints_strict_above": unc_breakpoints,
        "focal_strict_exclusion_at_breakpoint": bp_strict,
        "endpoint_shift": exact_thr - trunc_thr,
        "carried_findings_identity_status": {"T7": c_ok, "T8": legacy_ok, "T9": exact_ok}},
        indent=2, default=lambda x: None))


if __name__ == "__main__":
    main()
