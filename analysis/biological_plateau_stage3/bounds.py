#!/usr/bin/env python3
"""Composition bounds from whole-assembly counts and demonstrable site overlap.

For a whole-genome TC count G over N bases and a callable subset of M bases,
the subset GC fraction is bounded without per-site sequence by
    max(0, G - (N-M))/M <= GC_subset/M <= min(G, M)/M.
The same identity bounds a focal subset of size K inside a measured matched set
of size M with GC count G_m.  Unavailable matched coordinates and unknown focal
sizes are classified as nonidentifiable rather than silently substituted.
"""
from __future__ import annotations
import os, json, math
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
S3 = HERE
S2 = os.path.abspath(os.path.join(HERE, "..", "biological_plateau_stage2"))


def subset_bounds(G, N, M):
    """Exact interval for GC count/fraction in an M-base subset of an N-base set."""
    if M <= 0:
        return (np.nan, np.nan, False)
    lo = max(0.0, float(G) - (float(N) - float(M))) / float(M)
    hi = min(float(G), float(M)) / float(M)
    lo = min(max(lo, 0.0), 1.0); hi = min(max(hi, 0.0), 1.0)
    informative = bool(hi > lo and (hi - lo) < 1.0 - 1e-12 and not (lo <= 0.0 and hi >= 1.0))
    return (lo, hi, informative)


def focal_bounds(G_m, M, K):
    """Bounds on GC fraction in a K-base focal subset of an M-base measured set."""
    return subset_bounds(G_m, M, K)


def main():
    gc89 = pd.read_csv(os.path.join(S2, "stage2_empirical_gc_89.tsv"), sep="\t")
    md = pd.read_csv(os.path.join(S3, "stage3_matched_directions.tsv"), sep="\t")
    ms = pd.read_csv(os.path.join(S3, "stage3_matched_species.tsv"), sep="\t")
    exact_sp = pd.read_csv(os.path.join(S3, "stage3_exact_matched_species.tsv"), sep="\t")
    shared_sp = pd.read_csv(os.path.join(S3, "stage3_shared_matched_species.tsv"), sep="\t")
    fdir = pd.read_csv(os.path.join(S3, "stage3_crosswalk_frozen_pair_directions.tsv"), sep="\t")

    rows = []
    for r in gc89.sort_values("species_key").itertuples(index=False):
        fwd = md[(md.species_key == r.species_key) & (md.is_frozen_gc_pair == True) &
                 (md.query_assembly == r.gc_query_assembly) & (md.matched_assay_status == "ok")]
        if len(fwd) == 0:
            rows.append(dict(species_key=r.species_key, species_label=r.species_label,
                query_assembly=r.gc_query_assembly, status="unavailable_no_forward_matched_direction",
                missing_data="matched forward PAF/FASTA/callable coordinates"))
            continue
        d = fwd.iloc[0]
        N = int(r.genome_fasta_total_bases)
        # Frozen GC is reported to six decimals; include half-unit rounding uncertainty.
        g_frac = float(r.genome_gc_over_all_fasta_bases)
        # Frozen genome_gc_over_all_fasta_bases is reported to six decimal
        # places, implying ±0.0000005 as a fraction, i.e. ±0.5e-6 * N bases.
        G_lo = max(0.0, g_frac * N - 0.0000005 * N)
        G_hi = min(float(N), g_frac * N + 0.0000005 * N)
        M = int(d.callable)
        direct = float(d.query_gc) / M if M else np.nan
        lo, hi, informative = subset_bounds(G_lo, N, M)
        # Conservative interval using upper G and lower G: account G rounding
        lo_c = max(0.0, G_lo - (N - M)) / M if M else np.nan
        hi_c = min(G_hi, M) / M if M else np.nan
        lo_frac = max(0.0, g_frac - (1.0 - M / N)) / (M / N) if M and N else np.nan
        hi_frac = min(g_frac, M / N) / (M / N) if M and N else np.nan
        Mc = int(d.core_callable)
        direct_c = float(d.core_query_gc) / Mc if Mc else np.nan
        # Exact subset bound using the rounded whole-assembly GC count interval:
        # lower bound uses G_lo, upper bound uses G_hi (not G_lo for both).
        loc = max(0.0, G_lo - (N - Mc)) / Mc if Mc else np.nan
        hic = min(G_hi, Mc) / Mc if Mc else np.nan
        loc = min(max(loc, 0.0), 1.0) if Mc else np.nan
        hic = min(max(hic, 0.0), 1.0) if Mc else np.nan
        informat = bool(hi_c > lo_c and (hi_c - lo_c) < 1.0 - 1e-12 and not (lo_c <= 0.0 and hi_c >= 1.0))
        core_informat = bool(hic > loc and (hic - loc) < 1.0 - 1e-12 and not (loc <= 0.0 and hic >= 1.0))
        rows.append(dict(
            species_key=r.species_key, species_label=r.species_label,
            query_assembly=r.gc_query_assembly, genome_bases=N,
            genome_gc_fraction_reported=g_frac,
            genome_gc_count_lo=G_lo, genome_gc_count_hi=G_hi,
            callable_M=M, callable_fraction=M / N if N else np.nan,
            bound_lo=lo_c, bound_hi=hi_c, bound_width=hi_c - lo_c,
            informative=informat, identifiability=("informative" if informat else "nonidentifiable_full_interval"),
            direct_matched_query_gc=direct,
            direct_inside_bound=bool(lo_c - 1e-12 <= direct <= hi_c + 1e-12),
            core_callable_Mc=Mc, core_bound_lo=loc, core_bound_hi=hic,
            core_bound_width=hic - loc, core_informative=core_informat,
            direct_core_query_gc=direct_c,
            core_direct_inside_bound=bool(loc - 1e-12 <= direct_c <= hic + 1e-12),
            matched_fraction_of_genome=M / N if N else np.nan,
            missing_data_for_sharper_bound="matched-site sequence counts (available direct assay used for comparison); whole-assembly count bounds cannot replace site-set measurement"))
    bdf = pd.DataFrame(rows)
    bdf.to_csv(os.path.join(S3, "stage3_overlap_bounds.tsv"), sep="\t", index=False,
               float_format="%.12g")

    # Classification of comparisons not recoverable by matched coordinates.
    missing_dirs = fdir[~fdir.matched_source_available]
    miss_rows = []
    for r in missing_dirs.itertuples(index=False):
        miss_rows.append(dict(comparison=r.direction, species_key=r.species_key,
            comparison_type="frozen_pair_direction",
            status="nonidentifiable_unavailable_coordinates",
            reason=r.unavailable_reason,
            identifiability="nonidentifiable",
            missing_data="PAF/window matched coordinates and assembly-pair site counts; whole-genome counts alone do not identify matched-subset composition"))
    # Focal copying-site composition is not identified by aggregate aligned-core counts.
    for r in gc89.sort_values("species_key").itertuples(index=False):
        miss_rows.append(dict(comparison=f"focal_site_GC:{r.species_key}",
            species_key=r.species_key, comparison_type="focal_site_composition",
            status="nonidentifiable_without_independent_focal_annotation",
            reason="matched aggregate is over all representative aligned-core sites, not copying-affected focal sites",
            identifiability="nonidentifiable",
            missing_data="independent per-site focal copying/dispatching annotation and matched base counts at focal coordinates"))
    mdf = pd.DataFrame(miss_rows)
    mdf.to_csv(os.path.join(S3, "stage3_unavailable_comparisons.tsv"), sep="\t", index=False)

    # Synthetic validation of overlap bounds (deterministic, exact enumeration on small sets)
    synthetic = []
    rng = np.random.default_rng(20261230)
    for test_id, (N, M, G) in enumerate([(100, 40, 42), (100, 95, 42), (100, 50, 0),
                                         (100, 50, 100), (1000, 900, 420), (1000, 100, 420)]):
        lo, hi, info = subset_bounds(G, N, M)
        # exact feasible GC count in subset is intersection of [G-(N-M), G] with [0,M]
        ex_lo = max(0, G - (N - M)); ex_hi = min(G, M)
        # random subsets and check empirical subset GC lies in bound
        in_count = 0; ntest = 200
        for _ in range(ntest):
            idx = rng.choice(N, size=M, replace=False)
            sub = np.zeros(N, dtype=int); sub[:,]=0
            vals = np.zeros(N, dtype=int); vals[:G] = 1
            # random permutation of G ones across N
            vals = vals[rng.permutation(N)]
            gc = int(vals[idx].sum())
            in_count += int(ex_lo <= gc <= ex_hi)
        synthetic.append(dict(
            test_id=test_id, N=int(N), M=int(M), G=int(G),
            bound_lo=float(lo), bound_hi=float(hi),
            exact_subset_lo_count=int(ex_lo), exact_subset_hi_count=int(ex_hi),
            exact_lo_fraction=ex_lo / M if M else np.nan,
            exact_hi_fraction=ex_hi / M if M else np.nan,
            width=float(hi - lo), informative=bool(info),
            random_trials=ntest, random_within_exact_bound=in_count,
            ok=bool(in_count == ntest and abs(lo - ex_lo / M) < 1e-15 and abs(hi - ex_hi / M) < 1e-15)))
    syn = pd.DataFrame(synthetic)
    syn.to_csv(os.path.join(S3, "stage3_overlap_bound_tests.tsv"), sep="\t", index=False,
               float_format="%.12g")

    # Summary statistics and conservative empirical matched-site composition envelope.
    okb = bdf[bdf.get("bound_lo").notna()] if "bound_lo" in bdf else bdf
    direct_lo = float(ms.matched_all_gc_frac.min()); direct_hi = float(ms.matched_all_gc_frac.max())
    core_lo = float(ms.matched_core_gc_frac.min()); core_hi = float(ms.matched_core_gc_frac.max())
    prim_lo = float(ms.matched_primary_assembly_gc.min()); prim_hi = float(ms.matched_primary_assembly_gc.max())
    def env(s):
        x = pd.to_numeric(s, errors="coerce").dropna()
        return [float(x.min()), float(x.max())] if len(x) else [np.nan, np.nan]
    exact_all_env = env(exact_sp["exact_all_gc_frac"])
    exact_core_env = env(exact_sp["exact_core_gc_frac"])
    exact_prim_env = env(exact_sp["exact_primary_assembly_gc"])
    shared_all_env = env(shared_sp["shared_all_gc_frac"])
    shared_core_env = env(shared_sp["shared_core_gc_frac"])
    shared_prim_env = env(shared_sp["shared_primary_assembly_gc"])
    # Direction-level all matched GC as well
    okd = md[md.matched_assay_status == "ok"]
    dir_lo = float((okd.query_gc / okd.callable).min()); dir_hi = float((okd.query_gc / okd.callable).max())
    whole_lo = float(gc89.genome_gc_over_all_fasta_bases.min()); whole_hi = float(gc89.genome_gc_over_all_fasta_bases.max())
    site_set_los = [direct_lo, core_lo, prim_lo, dir_lo,
                    exact_all_env[0], exact_core_env[0], exact_prim_env[0],
                    shared_all_env[0], shared_core_env[0], shared_prim_env[0]]
    site_set_his = [direct_hi, core_hi, prim_hi, dir_hi,
                    exact_all_env[1], exact_core_env[1], exact_prim_env[1],
                    shared_all_env[1], shared_core_env[1], shared_prim_env[1]]
    emp_lo = min(x for x in site_set_los if np.isfinite(x))
    emp_hi = max(x for x in site_set_his if np.isfinite(x))
    overlap_hi = float(okb.bound_hi.max()) if len(okb) else np.nan
    overlap_lo = float(okb.bound_lo.min()) if len(okb) else np.nan
    summary = dict(
        species_with_forward_matched=int(len(okb)),
        all_direct_inside_overlap_bound=bool(okb.direct_inside_bound.all()),
        all_core_direct_inside_overlap_bound=bool(okb.core_direct_inside_bound.all()),
        overlap_bound_width_range=[float(okb.bound_width.min()), float(okb.bound_width.max())],
        core_bound_width_range=[float(okb.core_bound_width.min()), float(okb.core_bound_width.max())],
        informative_fraction=float(okb.informative.mean()),
        nonidentifiable_overlap_species=sorted(okb.loc[~okb.informative.astype(bool), "species_key"].tolist()) if len(okb) else [],
        informative_overlap_bound_envelope=[float(okb.loc[okb.informative.astype(bool), "bound_lo"].min()),
                                            float(okb.loc[okb.informative.astype(bool), "bound_hi"].max())] if okb.informative.astype(bool).any() else [None, None],
        direct_matched_envelope=[direct_lo, direct_hi],
        direct_core_envelope=[core_lo, core_hi],
        direct_primary_envelope=[prim_lo, prim_hi],
        direction_envelope=[dir_lo, dir_hi],
        exact_matched_envelope=exact_all_env,
        exact_core_envelope=exact_core_env,
        exact_primary_envelope=exact_prim_env,
        shared_matched_envelope=shared_all_env,
        shared_core_envelope=shared_core_env,
        shared_primary_envelope=shared_prim_env,
        site_set_envelopes={
            "sweepga_species_all": [direct_lo, direct_hi],
            "sweepga_species_core": [core_lo, core_hi],
            "sweepga_species_primary": [prim_lo, prim_hi],
            "sweepga_directions_all": [dir_lo, dir_hi],
            "exact_species_all": exact_all_env,
            "exact_species_core": exact_core_env,
            "exact_species_primary": exact_prim_env,
            "shared_species_all": shared_all_env,
            "shared_species_core": shared_core_env,
            "shared_species_primary": shared_prim_env,
        },
        whole_genome_envelope=[whole_lo, whole_hi],
        matched_empirical_envelope_union=[emp_lo, emp_hi],
        overlap_bound_envelope=[overlap_lo, overlap_hi],
        empirical_conservative_upper=max(emp_hi,
            float(okb.loc[okb.informative.astype(bool), "bound_hi"].max()) if okb.informative.astype(bool).any() else emp_hi,
            float(okb.loc[okb.core_informative.astype(bool), "core_bound_hi"].max()) if okb.core_informative.astype(bool).any() else emp_hi),
        informative_core_bound_envelope=[float(okb.loc[okb.core_informative.astype(bool), "core_bound_lo"].min()),
                                         float(okb.loc[okb.core_informative.astype(bool), "core_bound_hi"].max())] if okb.core_informative.astype(bool).any() else [None, None],
        core_informative_fraction=float(okb.core_informative.mean()),
        unavailable_comparisons=int(len(miss_rows)),
        unavailable_breakdown=mdf.comparison_type.value_counts().to_dict() if len(mdf) else {},
        aegotheles_gc_count_447140136_inside_rounded_interval=bool(abs(447140136 - float(gc89.loc[gc89.species_key == 'aegotheles_albertisi', 'genome_gc_over_all_fasta_bases'].iloc[0]) * int(gc89.loc[gc89.species_key == 'aegotheles_albertisi', 'genome_fasta_total_bases'].iloc[0])) <= 0.0000005 * int(gc89.loc[gc89.species_key == 'aegotheles_albertisi', 'genome_fasta_total_bases'].iloc[0]) + 1.0) if (gc89.species_key == 'aegotheles_albertisi').any() else None,
        synthetic_tests_all_ok=bool(syn.ok.all()),
        focal_site_nonidentifiable_count=int((mdf.comparison_type == "focal_site_composition").sum()),
    )
    json.dump(summary, open(os.path.join(S3, "stage3_bounds_summary.json"), "w"), indent=2, default=lambda x: None)
    print(json.dumps(summary, indent=2)[:3000])


if __name__ == "__main__":
    main()
