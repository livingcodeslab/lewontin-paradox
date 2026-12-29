#!/usr/bin/env python3
"""Focal copying / mutation-only background fixed-site mixture feasibility."""
from __future__ import annotations
import os, sys, math, json
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = HERE
sys.path.insert(0, HERE)
import model as sm

TARGET = 0.01643
BETA_CAP = 0.1
GC_LO, GC_HI = 0.386, 0.457
XD = np.linspace(8.0, 13.0, 4001)


def case_mixture(d, gm):
    """Evaluate mixture feasibility for one grid case on the dense Nc interval."""
    d = d.sort_values("log10Nc").reset_index(drop=True)
    x = d.log10Nc.to_numpy(float); logN = x * math.log(10.0)
    T = d["T"].to_numpy(float); beta = d["beta"].to_numpy(float)
    Terr_base = d["T_err_base"].to_numpy(float)
    T_coup = d["coupling_err"].to_numpy(float)
    Berr_base = d["beta_err_base"].to_numpy(float)
    Berr_extra = d["beta_err_extra"].to_numpy(float)
    splT = CubicSpline(logN, T, bc_type="not-a-knot")
    splB = CubicSpline(logN, beta, bc_type="not-a-knot")
    logNd = XD * math.log(10.0)
    Td = splT(logNd); bd = splB(logNd)
    eTb_d = np.interp(XD, x, Terr_base); eTc_d = np.interp(XD, x, T_coup)
    eBb_d = np.interp(XD, x, Berr_base); eBe_d = np.interp(XD, x, Berr_extra)
    errT = eTb_d + eTc_d; errB = eBb_d + eBe_d
    Tlo = Td - errT; Thi = Td + errT
    Blo = bd - errB; Bhi = bd + errB
    Nc = 10.0 ** XD
    p_c = float(gm.pstar)
    bg0 = gm.mutation_only_background_vec(Nc, 0.0)["T"]
    beta_bg0_h = gm.mutation_only_background_beta_vec(Nc, 0.0, h=5.0e-4)
    beta_bg0_h1 = gm.mutation_only_background_beta_vec(Nc, 0.0, h=1.0e-3)
    beta_bg0_err = np.abs(beta_bg0_h - beta_bg0_h1) + 1.0e-12
    f_comp_lo = GC_LO / p_c
    f_comp_hi = GC_HI / p_c
    f = f_comp_hi
    # aggregate diversity at best composition point p_bg=0, f=f_comp_hi
    Tagg = f * Td + (1.0 - f) * bg0
    Tagg_lo = f * Tlo + (1.0 - f) * bg0
    Tagg_hi = f * Thi + (1.0 - f) * bg0
    f_req = np.where(bg0 > TARGET,
                     np.where(bg0 - Thi > 0.0,
                              (bg0 - TARGET) / (bg0 - Thi), np.inf),
                     0.0)
    # background diversity ceiling at f_comp_hi
    Tbg_allowed = (TARGET - f * Thi) / (1.0 - f)
    # aggregate slope interval at f_comp_hi (conservative corner evaluation)
    prod_lo = np.minimum.reduce([Tlo * Blo, Tlo * Bhi, Thi * Blo, Thi * Bhi])
    prod_hi = np.maximum.reduce([Tlo * Blo, Tlo * Bhi, Thi * Blo, Thi * Bhi])
    Nlo = f * prod_lo + (1.0 - f) * bg0 * (beta_bg0_h - beta_bg0_err)
    Nhi = f * prod_hi + (1.0 - f) * bg0 * (beta_bg0_h + beta_bg0_err)
    rd = np.vstack([Nlo / Tagg_hi, Nlo / Tagg_lo, Nhi / Tagg_hi, Nhi / Tagg_lo])
    beta_agg_lo = np.min(rd, axis=0); beta_agg_hi = np.max(rd, axis=0)
    slope_feas = bool(np.all(beta_agg_lo >= -BETA_CAP) and np.all(beta_agg_hi <= BETA_CAP))
    div_feas = bool(np.all(Tagg_hi <= TARGET))
    # required background slope interval at maximum allowed background diversity
    valid = Tbg_allowed > 0
    Tagg_req = f * Td + (1.0 - f) * Tbg_allowed
    copy_term = f * Td * bd
    denom_bg = (1.0 - f) * Tbg_allowed
    bgb_lo = np.full_like(Td, np.nan); bgb_hi = np.full_like(Td, np.nan)
    bgb_lo[valid] = (-BETA_CAP * Tagg_req[valid] - copy_term[valid]) / denom_bg[valid]
    bgb_hi[valid] = (BETA_CAP * Tagg_req[valid] - copy_term[valid]) / denom_bg[valid]
    if np.any(valid):
        req_lo_worst = float(np.max(bgb_lo[valid]))
        req_hi_worst = float(np.min(bgb_hi[valid]))
        bg_viol = float(max(0.0,
                            np.max(bgb_lo[valid] - beta_bg0_h[valid]),
                            np.max(beta_bg0_h[valid] - bgb_hi[valid])))
        req_lo_hi = float(bgb_lo[-1]); req_hi_hi = float(bgb_hi[-1])
    else:
        req_lo_worst = req_hi_worst = bg_viol = req_lo_hi = req_hi_hi = np.nan
    # background diversity suppression factors
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = np.full_like(Tbg_allowed, np.nan, dtype=float)
        pos = (bg0 > 0) & (Tbg_allowed > 0)
        bad = (bg0 > 0) & (Tbg_allowed <= 0)
        ratio[pos] = bg0[pos] / Tbg_allowed[pos]
        ratio[bad] = np.inf
    if np.any(np.isinf(ratio)):
        ratio_max = float(np.inf)
    elif np.any(np.isfinite(ratio)):
        ratio_max = float(np.nanmax(ratio))
    else:
        ratio_max = np.nan
    ratio_hi = float(ratio[-1]) if (np.isfinite(ratio[-1]) or np.isinf(ratio[-1])) else np.nan
    # high-census analytical limit
    Tcinf = float(d.T_large_census.iloc[0])
    Tagg_inf = f * Tcinf + (1.0 - f) * 0.5
    Tbg_allowed_inf = (TARGET - f * Tcinf) / (1.0 - f)
    # sample p_bg values: best f at p_agg=GC_HI; verify no ordinary background works
    pb_samples = [0.0, 0.1, 0.2, 0.3, 0.386, 0.4215, 0.457]
    any_sample_feasible = False
    for pb in pb_samples:
        if pb > GC_HI: continue
        fs = (GC_HI - pb) / (p_c - pb)
        bgv = gm.mutation_only_background_vec(Nc, pb)["T"]
        tmax = float(np.max(fs * Thi + (1.0 - fs) * bgv))
        if tmax <= TARGET:
            # slope check only if diversity passes
            bbg = gm.mutation_only_background_beta_vec(Nc, pb, h=5.0e-4)
            be = np.abs(gm.mutation_only_background_beta_vec(Nc, pb, h=5.0e-4) -
                        gm.mutation_only_background_beta_vec(Nc, pb, h=1.0e-3)) + 1e-12
            # crude central slope check
            Nc_central = f * Td * bd + (1-f) * bgv * bbg
            b_cent = Nc_central / (f * Td + (1-f)*bgv)
            if np.all(np.abs(b_cent) <= BETA_CAP):
                any_sample_feasible = True
    return dict(
        p_c=p_c, f_comp_pbg0_min=float(f_comp_lo),
        f_comp_pbg0_max=float(f_comp_hi), f_comp_union_max=float(f_comp_hi),
        symmetric_pbg0_5_composition_feasible=False,
        symmetric_fail_reason="p_bg=0.5 > GC_high=0.457; any f>0 increases composition toward p_c>0.9",
        f_div_req_pbg0_max=float(np.max(f_req)),
        f_div_req_pbg0_at_highNc=float(f_req[-1]),
        gap_f_max_minus_req=float(f_comp_hi - np.max(f_req)),
        T_agg_hi_at_fmax_max=float(np.max(Tagg_hi)),
        T_agg_hi_at_fmax_min=float(np.min(Tagg_hi)),
        diversity_feasible_pbg0_bestcase=div_feas,
        T_bg_allowed_max_ceiling=float(np.min(Tbg_allowed)),
        T_bg_allowed_at_1e13=float(Tbg_allowed[-1]),
        T_bg0_min=float(np.min(bg0)), T_bg0_max=float(np.max(bg0)),
        bg_suppression_factor_max=ratio_max,
        bg_suppression_factor_at_1e13=ratio_hi,
        beta_agg_at_fmax_min_lo=float(np.min(beta_agg_lo)),
        beta_agg_at_fmax_max_hi=float(np.max(beta_agg_hi)),
        slope_feasible_pbg0_bestcase=slope_feas,
        beta_bg_required_lower_worst=req_lo_worst,
        beta_bg_required_upper_worst=req_hi_worst,
        beta_bg_required_lower_at_1e13=req_lo_hi,
        beta_bg_required_upper_at_1e13=req_hi_hi,
        beta_bg0_min=float(np.min(beta_bg0_h)),
        beta_bg0_max=float(np.max(beta_bg0_h)),
        beta_bg0_required_violation=bg_viol,
        high_census_T_agg_at_fmax=float(Tagg_inf),
        high_census_T_bg_allowed=float(Tbg_allowed_inf),
        high_census_joint_T_feasible=bool(Tagg_inf <= TARGET),
        high_census_suppression_factor=float(0.5 / Tbg_allowed_inf) if Tbg_allowed_inf > 0 else np.inf,
        ordinary_asymmetric_joint_feasible=bool(div_feas and slope_feas),
        pbg_samples_any_feasible=bool(any_sample_feasible),
        same_f_across_interval=True,
        dense_profile=dict(xd=XD, Td=Td, Thi=Thi, bd=bd, beta_agg_lo=beta_agg_lo,
                           beta_agg_hi=beta_agg_hi, Tagg_hi=Tagg_hi,
                           Tbg_allowed=Tbg_allowed, bg0=bg0, beta_bg0=beta_bg0_h,
                           bgb_lo=bgb_lo, bgb_hi=bgb_hi))


def main():
    stat = pd.read_csv(os.path.join(OUT, "stage2_stationary.tsv"), sep="\t")
    grid = pd.read_csv(os.path.join(HERE, "..", "biological_plateau_stage1",
                                    "stage1_parameter_grid.tsv"), sep="\t")[["delta", "mu", "U"]].drop_duplicates().reset_index(drop=True)
    summ = pd.read_csv(os.path.join(OUT, "stage2_grid_classifications.tsv"), sep="\t")
    rows = []; profiles = []
    base_idx = None
    for i, r in grid.iterrows():
        if abs(r.delta - 0.178) < 1e-12 and abs(r.mu - 4.608702686559481e-9) < 1e-20 and abs(r.U - 7.87e-6) < 1e-15:
            base_idx = int(i); break
    for (idx, scenario), d in stat.groupby(["combo_idx", "scenario"], sort=True):
        r = grid.iloc[int(idx)]
        gm = sm.GeneralModel(float(r.mu), float(r.U), float(r.delta))
        m = case_mixture(d, gm)
        prof = m.pop("dense_profile")
        rows.append(dict(combo_idx=int(idx), delta=float(r.delta), mu=float(r.mu),
                         U=float(r.U), scenario=scenario, **m))
        if int(idx) == base_idx:
            for j in range(len(prof["xd"])):
                profiles.append(dict(combo_idx=int(idx), scenario=scenario,
                                     log10Nc=float(prof["xd"][j]), Nc=float(10**prof["xd"][j]),
                                     T_c=float(prof["Td"][j]), T_c_hi=float(prof["Thi"][j]),
                                     beta_c=float(prof["bd"][j]),
                                     beta_agg_lo=float(prof["beta_agg_lo"][j]),
                                     beta_agg_hi=float(prof["beta_agg_hi"][j]),
                                     T_agg_hi=float(prof["Tagg_hi"][j]),
                                     T_bg_allowed=float(prof["Tbg_allowed"][j]),
                                     T_bg0=float(prof["bg0"][j]),
                                     beta_bg0=float(prof["beta_bg0"][j]),
                                     beta_bg_required_lo=float(prof["bgb_lo"][j]),
                                     beta_bg_required_hi=float(prof["bgb_hi"][j])))
    mdf = pd.DataFrame(rows).sort_values(["combo_idx", "scenario"]).reset_index(drop=True)
    mdf.to_csv(os.path.join(OUT, "stage2_mixture_summary.tsv"), sep="\t", index=False, float_format="%.12g")
    pd.DataFrame(profiles).to_csv(os.path.join(OUT, "stage2_mixture_baseline_profile.tsv"), sep="\t", index=False, float_format="%.12g")
    # denominator audit table: composition-permitted f for selected p_bg values at baseline p_c
    p_c = float(sm.GeneralModel(4.608702686559481e-9, 7.87e-6, 0.178).pstar)
    da = []
    for pb in [0.0, 0.1, 0.2, 0.3, 0.386, 0.4215, 0.457, 0.5]:
        if pb <= GC_HI:
            fl = max(0.0, (GC_LO - pb) / (p_c - pb))
            fh = (GC_HI - pb) / (p_c - pb)
            feasible = True; note = "composition-permitted; diversity still fails"
        else:
            fl = np.nan; fh = np.nan; feasible = False
            note = "background GC above observed GC_high; no nonnegative copying fraction"
        da.append(dict(baseline_p_c=p_c, p_bg=pb, f_min=fl, f_max=fh,
                       composition_feasible=feasible,
                       note=note))
    pd.DataFrame(da).to_csv(os.path.join(OUT, "stage2_denominator_audit.tsv"), sep="\t", index=False, float_format="%.12g")
    assumptions = [
        dict(assumption="matched_denominators",
             composition_denominator="same site set as diversity, copying fraction f",
             diversity_denominator="same site set, copying fraction f",
             comparable=True,
             consequence="p_agg=f*p_c+(1-f)*p_bg and T_agg=f*T_c+(1-f)*T_bg share the same weights; composition/diversity/slope intersection test applies."),
        dict(assumption="genome_wide_GC_vs_focal_diversity",
             composition_denominator="whole-genome GC including nonfocal bases",
             diversity_denominator="focal/marker sites only",
             comparable=False,
             consequence="f_GC and f_div need not be equal; a single f is not identified without the denominator conversion, so the matched-denominator impossibility result cannot be applied directly to such a pair."),
        dict(assumption="focal_GC_vs_genome_diversity",
             composition_denominator="focal/marker sites only",
             diversity_denominator="whole-genome average",
             comparable=False,
             consequence="same denominator mismatch; report focal and genome-wide estimands separately and match denominators before using the mixture inequalities."),
        dict(assumption="focal_only_estimand",
             composition_denominator="copying-affected focal sites only",
             diversity_denominator="copying-affected focal sites only",
             comparable=True,
             consequence="GC is p_c and diversity is T_c; mixture inequalities do not apply; this is the direct copying-site model branch."),
    ]
    pd.DataFrame(assumptions).to_csv(os.path.join(OUT, "stage2_denominator_assumptions.tsv"), sep="\t", index=False)
    print("mixture rows", len(mdf), "profiles", len(profiles))


if __name__ == "__main__":
    main()
