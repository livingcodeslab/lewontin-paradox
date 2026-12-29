#!/usr/bin/env python3
"""Executable assertions for Stage 7 principal findings."""
from __future__ import annotations
import os, json, math
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TARGET = 0.01643

def main():
    df = pd.read_csv(os.path.join(HERE, "stage7_stationary.tsv"), sep="\t")
    sc = pd.read_csv(os.path.join(HERE, "stage7_scenarios.tsv"), sep="\t")
    val = json.load(open(os.path.join(HERE, "stage7_validation_summary.json")))
    fj = pd.read_csv(os.path.join(HERE, "stage7_full2d_validation.tsv"), sep="\t")
    sv = pd.read_csv(os.path.join(HERE, "stage7_sensitivity_validation.tsv"), sep="\t")
    design = json.load(open(os.path.join(HERE, "stage7_design.json")))

    assert len(df) == 8 * 45, len(df)
    assert df.scenario.nunique() == 8
    assert np.isfinite(df[["T", "H", "QW", "QS", "beta", "beta_err", "T_err"]].to_numpy()).all()
    # component decomposition and error envelopes
    assert (df.QS > 0).all()
    assert np.max(np.abs(df["T"] - (df.H + df.QW + df.QS))) < 1e-12
    assert (df.T_err >= 0).all() and (df.beta_err >= 0).all()
    assert np.max(np.abs(df.T_lo - (df["T"] - df.T_err))) < 1e-12
    assert np.max(np.abs(df.T_hi - (df["T"] + df.T_err))) < 1e-12
    assert np.max(np.abs(df.beta_lo - (df.beta - df.beta_err))) < 1e-12
    # exact p-marginal H check against Stage 6 class_H_exact
    import sys
    sys.path.insert(0, HERE)
    import model as m
    for Nc in [1e8, 1e9, 1e10, 1e12, 1e13]:
        pm = m.p_moments(Nc)
        assert abs(pm["H"] - m.s6.class_H_exact(Nc)) < 1e-15
        assert pm["H_quad_err"] < 5e-11
        assert 0 < pm["QW"] < 1e-5
    # root values and propagated uncertainty
    roots = design["roots"]
    assert abs(roots["0.05"]["n2048"] - 4.44822225673831e-9) < 1e-18
    assert abs(roots["0.178"]["n2048"] - 2.04446225452558e-8) < 1e-18
    assert roots["0.05"]["rel_halfrange"] > 0 and roots["0.178"]["rel_halfrange"] > 0
    for _, row in sc.iterrows():
        if row.kind == "switching":
            assert row.lambda_rate > 0
            assert row.lambda_unc_rel > 0
    # truncation/solver sanity
    assert (df.trunc_err >= 0).all() and (df.qmin > -1e-9).all()
    # full-joint validation envelope
    assert float(fj.conditional_minus_full.abs().max()) <= 3.0e-6
    assert val["all_validations_passed"] is True
    assert val["exact_chain_min_switch_static"] > 0.002
    assert val["exact_chain_max_abs_sign_mean"] < 1e-8
    assert val["reduced_p1_max_abs_error"] < 5e-7
    assert val["static_limit_max_abs_error"] < 1e-9
    assert val["interpolation_audit_T_error"] < 2.0e-5
    assert val["interpolation_audit_beta_error"] < 5.0e-5
    assert val["galerkin_lowNc_max_abs_diff"] < 5.0e-7
    gv=pd.read_csv(os.path.join(HERE,"stage7_galerkin_validation.tsv"),sep="\t")
    b64=gv[gv.galerkin_beta_Nv64.notna()].galerkin_beta_Nv64
    assert len(b64)>0 and float(b64.min())>0.1
    # Nv convergence of total beta for g=.178 full root
    s178=gv[(gv.scenario=="sw_g0.178_full") & gv.galerkin_beta.notna() & (gv.galerkin_beta_Nv64.isna())]
    assert len(s178)>=2
    assert abs(float(s178.galerkin_beta.iloc[-1])-float(b64.iloc[0])) < 2e-3
    assert val["sensitivity_tests_all_sign_ok"] is True
    assert val["small_chain_sensitivity_max_err"] < 1e-6
    # root interval covers all n=128,256,512 estimates
    for gv in ("0.05","0.178"):
        r=design["roots"][gv]
        vals=[r["stage6_n128"],r["n256"],r["n512"],r["n2048"]]
        assert abs((r["central"]-0.5*(max(vals)+min(vals))))<1e-22
        assert r["central"]-r["halfrange"] <= min(vals)+1e-22
        assert r["central"]+r["halfrange"] >= max(vals)-1e-22
    # stationary sensitivity method validation: sign agreement and x=10 closeness
    pstar = float(m.PSTAR)
    for x in [10.0, 11.0, 12.0]:
        d = df[(df.scenario == "sw_g0.05_full") & (df.log10Nc == x)].iloc[0]
        dv = sv[sv.log10Nc == x].sort_values("Nseg").iloc[-1]
        beta_imp = pstar * pstar * float(dv["dQ_dlogNc_implicit"]) / float(d["T"])
        assert beta_imp > 0 and float(d.beta) > 0
        if x == 10.0:
            assert abs(beta_imp - float(d.beta)) / beta_imp < 0.06, (beta_imp, d.beta)
    # classifications of principal findings
    status = dict(zip(sc.scenario, sc.status))
    assert status["permanent_g0.014"] == "unresolved"
    assert status["permanent_g0.05"] == "unresolved"
    assert status["permanent_g0.178"] == "unresolved"
    assert status["sw_g0.05_half"] == "unresolved"
    assert status["sw_g0.05_full"] == "excluded"
    assert status["sw_g0.178_half"] == "unresolved"
    assert status["sw_g0.178_full"] == "excluded"
    assert status["ws_only"] == "excluded"
    # endpoint statuses
    ep = {r.scenario: (r.endpoint_low_status, r.endpoint_high_status) for _, r in sc.iterrows()}
    assert ep["permanent_g0.014"] == ("supported", "unresolved")
    assert ep["sw_g0.05_half"][0] == "supported" and ep["sw_g0.05_half"][1] == "unresolved"
    assert ep["sw_g0.05_full"][0] == "excluded" and ep["sw_g0.05_full"][1] == "unresolved"
    assert ep["sw_g0.178_full"][0] == "excluded" and ep["sw_g0.178_full"][1] == "unresolved"
    assert ep["ws_only"] == ("excluded", "excluded")
    # controlled low-census violation for full-root scenarios
    for name in ("sw_g0.05_full", "sw_g0.178_full"):
        d = df[(df.scenario == name) & (df.log10Nc == 8.0)].iloc[0]
        assert float(d.beta_lo) > 0.1, (name, d.beta_lo)
    # supported spacing and five-decade status changes
    for name in ("permanent_g0.014", "permanent_g0.05", "permanent_g0.178"):
        row = sc[sc.scenario == name].iloc[0]
        assert row.status == "unresolved"
    assert "possible_overlap->unresolved" in set(sc.stage6_change)
    assert "possible_overlap->excluded" in set(sc.stage6_change)
    # finite-population correction sign at controlled low census and near-zero high census
    for name in ("sw_g0.05_half", "sw_g0.05_full", "sw_g0.178_half", "sw_g0.178_full"):
        d = df[(df.scenario == name) & (df.log10Nc == 8.0)].iloc[0]
        assert float(d.T_minus_limit) < -1e-4
    # error budget constants documented
    eb = design["error_budget"]
    assert "3e-6" in eb["coupling"] and "1e-6" in eb["coupling"]
    out = dict(all_checks_passed=True, n_rows=int(len(df)),
               principal_status=status,
               exact_chain_min_switch_static=val["exact_chain_min_switch_static"],
               reduced_p1_max_abs_error=val["reduced_p1_max_abs_error"],
               full_joint_max_abs_diff=val["full_joint_max_abs_diff"],
               max_abs_Tminuslimit_at_1e8=float(
                   df[df.log10Nc == 8.0].T_minus_limit.abs().max()))
    json.dump(out, open(os.path.join(HERE, "stage7_metrics.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
