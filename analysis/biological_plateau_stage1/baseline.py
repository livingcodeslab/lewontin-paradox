#!/usr/bin/env python3
"""Biologically resolved plateau baseline from audited Stage 7 tables.

Reads Stage 7 finite-population stationary results and error envelopes without
modifying historical classifications.  Primary criterion (DIRECTION.md):
T <= 0.01643 and |beta| <= 0.1 over Nc=1e8..1e13 including uncertainty.
Preserves original 0 <= beta <= 0.1 criterion and correction-sign status as
separate diagnostics, and quantifies reliance on the conditional-slice
coupling-envelope transfer assumption by scaling coupling error components.
"""
from __future__ import annotations
import os, json, math
import numpy as np, pandas as pd
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
STAGE7 = os.path.join(REPO, "analysis", "molecular_origins_stage7")
OUT = HERE
TARGET = 0.01643
BETA_CAP = 0.1
E_COUPLING_SLOPE_DEX = 1.0e-6
LN10 = math.log(10.0)


def load_tables():
    stat = pd.read_csv(os.path.join(STAGE7, "stage7_stationary.tsv"), sep="\t")
    scen = pd.read_csv(os.path.join(STAGE7, "stage7_scenarios.tsv"), sep="\t")
    return stat, scen


def dense_arrays(d, scale=1.0):
    d = d.sort_values("log10Nc")
    x = d.log10Nc.to_numpy(float)
    ln = x * LN10
    T = d["T"].to_numpy(float)
    beta = d.beta.to_numpy(float)
    cpl = d.coupling_err.to_numpy(float)
    Te = d["T_err"].to_numpy(float)
    be = d.beta_err.to_numpy(float)
    # Coupling-slope contribution embedded in Stage 7 beta_err follows Stage 7
    # convention: (E_COUPLING_SLOPE_DEX / ln10) / T for non-W/S rows.
    nonws = d.kind.to_numpy() != "ws_only"
    cpld = np.where(nonws, (E_COUPLING_SLOPE_DEX / LN10) / T, 0.0)
    Te_s = Te + (scale - 1.0) * cpl
    be_s = be + (scale - 1.0) * cpld
    spT = CubicSpline(ln, T, bc_type="not-a-knot")
    spB = CubicSpline(ln, beta, bc_type="not-a-knot")
    xd = np.linspace(8.0, 13.0, 4001)
    ld = xd * LN10
    Td = spT(ld)
    bd = spB(ld)
    eT = np.interp(xd, x, Te_s)
    eB = np.interp(xd, x, be_s)
    return dict(x=x, xd=xd, Td=Td, bd=bd, eT=eT, eB=eB,
                Tlo=Td - eT, Thi=Td + eT, Blo=bd - eB, Bhi=bd + eB,
                spT=spT, spB=spB, ld=ld)


def masks(a, criterion="two_sided"):
    if criterion == "two_sided":
        nom = (a["Td"] <= TARGET) & (np.abs(a["bd"]) <= BETA_CAP)
        sup = (a["Thi"] <= TARGET) & (a["Blo"] >= -BETA_CAP) & (a["Bhi"] <= BETA_CAP)
        exc = ((a["Tlo"] > TARGET) | (a["Blo"] > BETA_CAP) |
               (a["Bhi"] < -BETA_CAP))
    elif criterion == "old_one_sided":
        nom = (a["Td"] <= TARGET) & (a["bd"] >= 0.0) & (a["bd"] <= BETA_CAP)
        sup = (a["Thi"] <= TARGET) & (a["Blo"] >= 0.0) & (a["Bhi"] <= BETA_CAP)
        exc = ((a["Tlo"] > TARGET) | (a["Bhi"] < 0.0) |
               (a["Blo"] > BETA_CAP))
    else:
        raise ValueError(criterion)
    return nom, sup, exc


def spans(xd, mask, precision=5):
    out = []
    if not np.any(mask):
        return out
    idx = np.where(mask)[0]
    start = prev = int(idx[0])
    for k in idx[1:]:
        k = int(k)
        if k == prev + 1:
            prev = k
        else:
            out.append([round(float(xd[start]), precision), round(float(xd[prev]), precision)])
            start = prev = k
    out.append([round(float(xd[start]), precision), round(float(xd[prev]), precision)])
    return out


def classify(a, criterion="two_sided"):
    nom, sup, exc = masks(a, criterion)
    if np.all(sup):
        status = "supported"
    elif np.any(exc):
        status = "excluded"
    else:
        status = "unresolved"
    return dict(status=status, nominal_spans=spans(a["xd"], nom),
                supported_spans=spans(a["xd"], sup),
                excluded_spans=spans(a["xd"], exc),
                nominal_mask=nom, supported_mask=sup, excluded_mask=exc)


def endpoint_status(a, idx, criterion="two_sided"):
    Tlo = float(a["Tlo"][idx]); Thi = float(a["Thi"][idx])
    Blo = float(a["Blo"][idx]); Bhi = float(a["Bhi"][idx])
    if criterion == "two_sided":
        if Thi <= TARGET and Blo >= -BETA_CAP and Bhi <= BETA_CAP:
            return "supported"
        if Tlo > TARGET or Blo > BETA_CAP or Bhi < -BETA_CAP:
            return "excluded"
    return "unresolved"


def main():
    stat, scen = load_tables()
    scen_by = scen.set_index("scenario")
    rows = []
    res = {}
    for name in sorted(stat.scenario.unique()):
        d = stat[stat.scenario == name]
        a = dense_arrays(d, 1.0)
        c2 = classify(a, "two_sided")
        c1 = classify(a, "old_one_sided")
        # compare with stored historical Stage 7 status
        st7 = str(scen_by.loc[name, "status"])
        st7_nom_spans = json.loads(scen_by.loc[name, "nominal_spans_json"])
        st7_sup_spans = json.loads(scen_by.loc[name, "supported_spans_json"])
        st7_exc_spans = json.loads(scen_by.loc[name, "excluded_spans_json"])
        ep_lo = endpoint_status(a, 0, "two_sided")
        ep_hi = endpoint_status(a, -1, "two_sided")
        # correctness checks against historical one-sided classification
        assert c1["status"] == st7, (name, c1["status"], st7)
        assert c1["supported_spans"] == st7_sup_spans, (name, c1["supported_spans"], st7_sup_spans)
        assert c1["excluded_spans"] == st7_exc_spans, (name, c1["excluded_spans"], st7_exc_spans)
        # margins over dense interval
        T_margin_min = float(np.min(TARGET - a["Thi"]))
        beta_upper_margin_min = float(np.min(BETA_CAP - a["Bhi"]))
        beta_lower_margin_min = float(np.min(a["Blo"] + BETA_CAP))
        res[name] = dict(a=a, c2=c2, c1=c1, d=d, ep_lo=ep_lo, ep_hi=ep_hi,
                         margins=(T_margin_min, beta_upper_margin_min, beta_lower_margin_min))
        rows.append(dict(
            scenario=name, kind=d.kind.iloc[0], g=float(d.g.iloc[0]),
            lambda_rate=float(d.lambda_rate.iloc[0]),
            primary_status_abs_beta=c2["status"],
            old_one_sided_status=c1["status"],
            historical_stage7_status=st7,
            endpoint_low_status_two_sided=ep_lo,
            endpoint_high_status_two_sided=ep_hi,
            T_min_lo=float(a["Tlo"].min()), T_max_hi=float(a["Thi"].max()),
            beta_min_lo=float(a["Blo"].min()), beta_max_hi=float(a["Bhi"].max()),
            T_cap_margin_min=T_margin_min,
            beta_upper_margin_min=beta_upper_margin_min,
            beta_lower_margin_min=beta_lower_margin_min,
            nominal_spans_json=json.dumps(c2["nominal_spans"]),
            supported_spans_json=json.dumps(c2["supported_spans"]),
            excluded_spans_json=json.dumps(c2["excluded_spans"]),
            old_nominal_spans_json=json.dumps(c1["nominal_spans"]),
            old_supported_spans_json=json.dumps(c1["supported_spans"]),
            old_excluded_spans_json=json.dumps(c1["excluded_spans"]),
        ))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "stage1_primary_classification.tsv"), sep="\t",
               index=False, float_format="%.12g")

    # correction-sign diagnostics (preserve as separate diagnostic)
    sign_rows = []
    for name in sorted(stat.scenario.unique()):
        d = stat[stat.scenario == name].sort_values("log10Nc")
        for st in ("below_controlled", "above_controlled", "unresolved"):
            dd = d[d.correction_sign_status == st]
            if len(dd):
                sign_rows.append(dict(scenario=name, sign_status=st,
                                      n_points=int(len(dd)),
                                      log10Nc_min=float(dd.log10Nc.min()),
                                      log10Nc_max=float(dd.log10Nc.max()),
                                      span_dex=float(dd.log10Nc.max() - dd.log10Nc.min()),
                                      T_minus_limit_min=float(dd.T_minus_limit.min()),
                                      T_minus_limit_max=float(dd.T_minus_limit.max())))
    pd.DataFrame(sign_rows).to_csv(os.path.join(OUT, "stage1_correction_sign_diagnostics.tsv"),
                                   sep="\t", index=False, float_format="%.12g")

    # coupling-envelope scaling sensitivity
    scales = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 10.0, 100.0, 1000.0]
    srows = []
    for scale in scales:
        for name in sorted(stat.scenario.unique()):
            d = stat[stat.scenario == name]
            a = dense_arrays(d, scale)
            c = classify(a, "two_sided")
            srows.append(dict(coupling_scale=scale, scenario=name,
                              status=c["status"],
                              T_max_hi=float(a["Thi"].max()),
                              T_min_lo=float(a["Tlo"].min()),
                              beta_max_hi=float(a["Bhi"].max()),
                              beta_min_lo=float(a["Blo"].min()),
                              supported_spans_json=json.dumps(c["supported_spans"]),
                              excluded_spans_json=json.dumps(c["excluded_spans"])))
    sdf = pd.DataFrame(srows)
    sdf.to_csv(os.path.join(OUT, "stage1_coupling_sensitivity.tsv"), sep="\t",
               index=False, float_format="%.12g")

    # analytic maximum coupling scale preserving baseline support, and exact
    # excluded->unresolved flip scales for baseline-excluded rows; sampled
    # first status-change scales are stored separately as upper bounds only
    critical_rows = []
    for name in sorted(stat.scenario.unique()):
        d = stat[stat.scenario == name].sort_values("log10Nc")
        a = dense_arrays(d, 1.0)
        base_status = classify(a, "two_sided")["status"]
        sampled_flip = None
        for sc in [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 10.0, 100.0, 1000.0, 1e4]:
            st = classify(dense_arrays(d, sc), "two_sided")["status"]
            if st != base_status:
                sampled_flip = sc; break
        if base_status != "supported":
            calc_scale = None; calc_label = "not applicable"
            if base_status == "excluded":
                a0 = dense_arrays(d, 0.0); a1 = dense_arrays(d, 1.0)
                Td = a1["Td"]; bd = a1["bd"]
                eT0 = a0["eT"]; eB0 = a0["eB"]
                eTc = a1["eT"] - a0["eT"]; eBc = a1["eB"] - a0["eB"]
                roots = []
                for label, num, den in [
                    ("T_lower_above_cap", Td - eT0 - TARGET, eTc),
                    ("beta_lower_above_cap", bd - eB0 - BETA_CAP, eBc),
                    ("beta_upper_below_neg_cap", -BETA_CAP - bd - eB0, eBc),
                ]:
                    mask = (num > 0) & (den > 1e-30)
                    if np.any(mask):
                        vals = num[mask] / den[mask]
                        j = int(np.argmax(vals))
                        roots.append((float(vals[j]), label))
                if roots:
                    calc_scale, calc_label = max(roots)
            critical_rows.append(dict(scenario=name, baseline_status=base_status,
                             critical_scale=calc_scale,
                             kind=("calculated_status_flip_scale" if calc_scale is not None
                                   else "not_flipped_in_checked_range"),
                             critical_constraint=calc_label,
                             sampled_first_status_change_scale=sampled_flip))
            continue
        x = d.log10Nc.to_numpy(float); ln = x * LN10
        T = d["T"].to_numpy(float); beta = d.beta.to_numpy(float)
        cpl = d.coupling_err.to_numpy(float)
        Te = d["T_err"].to_numpy(float); be = d.beta_err.to_numpy(float)
        nonws = d.kind.to_numpy() != "ws_only"
        cpld = np.where(nonws, (E_COUPLING_SLOPE_DEX / LN10) / T, 0.0)
        spT = CubicSpline(ln, T, bc_type="not-a-knot")
        spB = CubicSpline(ln, beta, bc_type="not-a-knot")
        xd = a["xd"]; ld = xd * LN10
        Td = spT(ld); bd = spB(ld)
        eT0 = np.interp(xd, x, Te - cpl); eB0 = np.interp(xd, x, be - cpld)
        eTc = np.interp(xd, x, cpl); eBc = np.interp(xd, x, cpld)
        # constraints valid for all dense points:
        # Td + eT0 + s*eTc <= cap -> s <= (cap-Td-eT0)/eTc
        # bd + eB0 + s*eBc <= cap -> s <= (cap-bd-eB0)/eBc
        # bd - eB0 - s*eBc >= -cap -> s <= (bd-eB0+cap)/eBc
        cand = []
        for num, den, label in [
            (TARGET - Td - eT0, eTc, "T_upper"),
            (BETA_CAP - bd - eB0, eBc, "beta_upper"),
            (bd - eB0 + BETA_CAP, eBc, "beta_lower"),
        ]:
            ok = den > 1e-30
            if np.any(ok):
                vals = num[ok] / den[ok]
                i = int(np.argmin(vals))
                cand.append((float(vals[i]), label))
        smax, lab = min(cand)
        # if outside dense? ensure baseline supported => smax >= 1
        critical_rows.append(dict(scenario=name, baseline_status=base_status,
                         critical_scale=smax, kind="analytic_support_loss_scale",
                         critical_constraint=lab,
                         sampled_first_status_change_scale=sampled_flip))
    cdf = pd.DataFrame(critical_rows)
    cdf.to_csv(os.path.join(OUT, "stage1_coupling_critical_scale.tsv"), sep="\t",
               index=False, float_format="%.12g")

    # compact list of statuses under baseline and with zero coupling / scaled coupling
    changed_1000 = [name for name in sorted(stat.scenario.unique())
                    if str(sdf[(sdf.coupling_scale == 1000.0) & (sdf.scenario == name)]["status"].iloc[0]) !=
                       str(out.loc[out.scenario == name, "primary_status_abs_beta"].iloc[0])]
    changed_100 = [name for name in sorted(stat.scenario.unique())
                   if str(sdf[(sdf.coupling_scale == 100.0) & (sdf.scenario == name)]["status"].iloc[0]) !=
                      str(out.loc[out.scenario == name, "primary_status_abs_beta"].iloc[0])]
    summary = {
        "baseline_two_sided_status": {r.scenario: r.primary_status_abs_beta for r in out.itertuples()},
        "zero_coupling_status": {r.scenario: r.status for r in sdf[sdf.coupling_scale == 0.0].itertuples()},
        "historical_one_sided_status_preserved": {r.scenario: r.historical_stage7_status for r in out.itertuples()},
        "all_historical_classifications_match_stage7": bool(
            all(out.old_one_sided_status == out.historical_stage7_status)),
        "coupling_scaling_range_checked": [0.0, 1000.0],
        "statuses_unchanged_at_scale_100": bool(len(changed_100) == 0),
        "status_changes_at_scale_1000": changed_1000,
        "n_status_changes_at_scale_1000": int(len(changed_1000)),
        "critical_scale": {r.scenario: (None if pd.isna(r.critical_scale) else float(r.critical_scale)) for r in cdf.itertuples()},
        "critical_scale_kind": {r.scenario: r.kind for r in cdf.itertuples()},
        "critical_scale_constraint": {r.scenario: r.critical_constraint for r in cdf.itertuples()},
        "sampled_first_status_change_scale": {r.scenario: (None if pd.isna(r.sampled_first_status_change_scale) else float(r.sampled_first_status_change_scale)) for r in cdf.itertuples()},
        "critical_scale_note": "critical_scale reports analytic support-loss scales for supported rows and exact calculated excluded->unresolved flip scales for full-root switching rows; sampled_first_status_change_scale is only the first sampled sensitivity-grid scale showing a status change (an upper bound, not a threshold)",
        "coupling_assumption": "reported Stage 7 coupling envelope transfer is an assumption; primary statuses are unchanged over coupling scale 0..100 (zero coupling is a diagnostic assuming zero approximation error, not proof of independence from transfer), while at 1000x five statuses change as recorded in stage1_coupling_sensitivity.tsv; sampled 1000x/10000x changes are not exact thresholds",
        "primary_criterion": "T <= 0.01643 and |beta| <= 0.1 over Nc=1e8..1e13 including uncertainty",
    }
    json.dump(summary, open(os.path.join(OUT, "stage1_baseline_metrics.json"), "w"), indent=2)
    print(out[["scenario", "primary_status_abs_beta", "old_one_sided_status",
               "endpoint_low_status_two_sided", "endpoint_high_status_two_sided"]].to_string(index=False))
    print("\ncritical scales")
    print(cdf.to_string(index=False))
    # assertions
    assert out.loc[out.scenario.isin(["permanent_g0.014","permanent_g0.05","permanent_g0.178","sw_g0.05_half","sw_g0.178_half"]), "primary_status_abs_beta"].tolist() == ["supported"]*5
    assert out.loc[out.scenario == "ws_only", "primary_status_abs_beta"].iloc[0] == "excluded"
    assert summary["all_historical_classifications_match_stage7"]
    assert len(changed_100) == 0
    assert len(changed_1000) == 5
    cmap = {r.scenario: r for r in cdf.itertuples()}
    assert abs(float(cmap["sw_g0.05_full"].critical_scale) - 714.2400555135) < 1e-5
    assert abs(float(cmap["sw_g0.178_full"].critical_scale) - 1494.227842865) < 1e-5
    assert float(cmap["sw_g0.05_full"].sampled_first_status_change_scale) == 1000.0
    assert float(cmap["sw_g0.178_full"].sampled_first_status_change_scale) == 10000.0


if __name__ == "__main__":
    main()
