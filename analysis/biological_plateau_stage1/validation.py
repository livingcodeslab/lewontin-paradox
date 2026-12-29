#!/usr/bin/env python3
"""Independent checks for Stage 1 baseline, generalized model and robustness tables."""
from __future__ import annotations
import os, sys, json, math, importlib.util, hashlib
import numpy as np, pandas as pd
from scipy.optimize import brentq
from scipy.stats import binom as binom_dist

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import model as gm
import baseline as bl

OUT = HERE
TARGET = 0.01643

def load_mod(name, rel):
    p = os.path.join(REPO, rel)
    spec = importlib.util.spec_from_file_location(name, p)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def main():
    # 1. Generalized model must reproduce audited Stage 6 baseline exactly at calibrated parameters.
    s6 = load_mod("stage6_val", "analysis/molecular_origins_stage6/model.py")
    m = gm.GeneralModel(s6.MU, s6.U, s6.DELTA)
    diffs = {"pstar": abs(m.pstar - s6.pstar())}
    for g in (0.014, 0.05, 0.178):
        diffs[f"static_{g}"] = abs(m.static_total(g) - float(s6.static_fixed_point(g)["total"]))
        lm = s6.lambda_max(g, n=128)
        diffs[f"large_half_{g}"] = abs(m.large_census(g, 0.5*lm, n=128) -
                                        s6.large_census_limit(g, 0.5*lm, n=128))
        diffs[f"large_full_{g}"] = abs(m.large_census(g, lm, n=128) -
                                        s6.large_census_limit(g, lm, n=128))
        lmg = m.lambda_max(g, n=128)
        diffs[f"root_{g}"] = abs(lmg - lm) / lm
    max_model_diff = max(diffs.values())
    assert max_model_diff < 1e-10, diffs

    # 2. Independent linear-interpolation classification agrees with cubic-spline baseline.
    stat, scen = bl.load_tables()
    linear_status = {}
    for name in sorted(stat.scenario.unique()):
        d = stat[stat.scenario == name].sort_values("log10Nc")
        x = d.log10Nc.to_numpy(float)
        xd = np.linspace(8.0, 13.0, 4001)
        T = np.interp(xd, x, d["T"].to_numpy(float))
        b = np.interp(xd, x, d.beta.to_numpy(float))
        eT = np.interp(xd, x, d["T_err"].to_numpy(float))
        eB = np.interp(xd, x, d.beta_err.to_numpy(float))
        sup = (T + eT <= TARGET) & (b - eB >= -0.1) & (b + eB <= 0.1)
        exc = (T - eT > TARGET) | (b - eB > 0.1) | (b + eB < -0.1)
        linear_status[name] = "supported" if sup.all() else ("excluded" if exc.any() else "unresolved")
    pc = pd.read_csv(os.path.join(OUT, "stage1_primary_classification.tsv"), sep="\t")
    cubic_status = dict(zip(pc.scenario, pc.primary_status_abs_beta))
    assert linear_status == cubic_status, (linear_status, cubic_status)

    # 3. Coupling critical-scale independent verification (supported rows).
    crit = pd.read_csv(os.path.join(OUT, "stage1_coupling_critical_scale.tsv"), sep="\t")
    crit_checks = []
    for r in crit.itertuples():
        d = stat[stat.scenario == r.scenario]
        if r.baseline_status == "supported":
            s = float(r.critical_scale)
            low = bl.classify(bl.dense_arrays(d, max(0.0, s*0.999)), "two_sided")["status"]
            high = bl.classify(bl.dense_arrays(d, s*1.001), "two_sided")["status"]
            assert low == "supported", (r.scenario, s, low)
            assert high != "supported", (r.scenario, s, high)
            crit_checks.append(dict(scenario=r.scenario, critical_scale=s,
                                    status_below=low, status_above=high,
                                    constraint=r.critical_constraint))
        else:
            # excluded baseline must remain excluded without coupling transfer (scale 0)
            st0 = bl.classify(bl.dense_arrays(d, 0.0), "two_sided")["status"]
            assert st0 == r.baseline_status, (r.scenario, st0, r.baseline_status)
            if r.scenario in ("sw_g0.05_full", "sw_g0.178_full"):
                exp = 714.2400555135089 if r.scenario == "sw_g0.05_full" else 1494.2278428651439
                assert abs(float(r.critical_scale) - exp) < 1e-5
                assert r.kind == "calculated_status_flip_scale"
                assert bl.classify(bl.dense_arrays(d, exp*0.999), "two_sided")["status"] == "excluded"
                assert bl.classify(bl.dense_arrays(d, exp*1.001), "two_sided")["status"] == "unresolved"
                assert float(r.sampled_first_status_change_scale) == (1000.0 if r.scenario == "sw_g0.05_full" else 10000.0)
    pd.DataFrame(crit_checks).to_csv(os.path.join(OUT, "stage1_coupling_critical_validation.tsv"),
                                     sep="\t", index=False, float_format="%.12g")

    # 4. Robustness / matched-alternative independent formulas.
    grid = pd.read_csv(os.path.join(OUT, "stage1_parameter_grid.tsv"), sep="\t")
    assert len(grid) == 90
    # p* must solve the class-drift equilibrium equation independently
    drift_resid = []
    for r in grid.itertuples():
        p = r.pstar
        a = 2.0*r.mu/3.0; s = 2.0*r.U*r.delta
        drift_resid.append(abs(s*p*(1-p) + a*(1-2*p)))
    max_drift_resid = max(drift_resid)
    assert max_drift_resid < 1e-12
    assert grid.pstar.min() > 0.99
    comp = pd.read_csv(os.path.join(OUT, "stage1_composition_check.tsv"), sep="\t")
    assert (comp.pstar_gc_prediction > comp.observed_gc_high).all()
    assert np.all(~comp.required_eta_admissible)
    for r in comp.itertuples():
        p_mid = 0.5 * (r.observed_gc_low + r.observed_gc_high)
        expected = 2*p_mid - 1 - (3.0*r.U*r.delta/r.mu)*p_mid*(1-p_mid)
        assert abs(r.required_eta_to_hold_observed_mid - expected) < 1e-9, (r.delta,r.mu,r.U)
        assert r.required_eta_to_hold_observed_mid < -1.0
    assert comp.required_eta_to_hold_observed_mid.min() > -560
    assert comp.required_eta_to_hold_observed_mid.max() < -30
    alt = pd.read_csv(os.path.join(OUT, "stage1_matched_alternatives.tsv"), sep="\t")
    alt_by = alt.set_index("alternative")
    assert bool(alt_by.loc["copying_only_baseline_pstar", "T_le_cap"]) is True
    for key in ["mutation_only_matching_baseline_p", "mutation_only_observed_gc_mid",
                "eventwise_orientation_averaged", "neutral_no_bias"]:
        assert bool(alt_by.loc[key, "T_le_cap"]) is False
        assert bool(alt_by.loc[key, "admissible"]) is True
    assert bool(alt_by.loc["copying_plus_opposing_mutation_observed_gc", "admissible"]) is False
    for key, p_end in [("mutation_only_observed_gc_low", 0.386),
                       ("mutation_only_observed_gc_high", 0.457)]:
        assert abs(float(alt_by.loc[key, "mutation_eta"]) - (2*p_end - 1)) < 1e-12
        assert abs(float(alt_by.loc[key, "high_census_T"]) - (0.5 + p_end*(1-p_end))) < 1e-12
        assert bool(alt_by.loc[key, "T_le_cap"]) is False
        assert bool(alt_by.loc[key, "admissible"]) is True
    assert abs(float(alt_by.loc["mutation_only_matching_baseline_p", "mutation_eta"]) -
               (2*m.pstar - 1)) < 1e-12
    # analytic mutation-only high-M total formula T=1/2+p(1-p)>=1/2
    p_test = np.linspace(0,1,101)
    T_mut = 0.5 + p_test*(1-p_test)
    assert T_mut.min() >= 0.5 - 1e-15

    # 5. Orientation and aggregate tables independently rechecked.
    ori = pd.read_csv(os.path.join(OUT, "stage1_orientation_check.tsv"), sep="\t")
    for nc in sorted(ori.Nc.unique()):
        sub = ori[ori.Nc == nc].set_index("mode")
        assert sub.loc["within_site_persistent", "total_diversity"] <= TARGET
        assert sub.loc["eventwise_orientation_average", "total_diversity"] > TARGET
        assert sub.loc["pooled_frequency", "total_diversity"] > TARGET
    agg = pd.read_csv(os.path.join(OUT, "stage1_aggregate_observations.tsv"), sep="\t")
    for r in agg.itertuples():
        d = pd.read_csv(os.path.join(REPO, r.source_path), sep="\t")
        scr = d[(d["has_census"] == True) & (d["flag"] == 0)].copy()  # noqa: E712
        if r.dataset == "screened_census_species":
            sub = scr
        elif r.dataset == "screened_target_census_range":
            sub = scr[(scr["nc"] >= 1e8) & (scr["nc"] <= 1e13)].copy()
        else:
            raise AssertionError(r.dataset)
        v = pd.to_numeric(sub["pi_total"], errors="coerce").dropna()
        assert r.n_rows == len(sub) and r.n_pi_total == len(v)
        assert abs(r.pi_total_median - float(v.median())) < 1e-10
        assert abs(r.fraction_le_cap - float((v <= TARGET).mean())) < 1e-10
        assert r.target_range_n == 33
        assert abs(r.target_range_fraction_le_cap - 1.0) < 1e-12
        assert hashlib.sha256(open(os.path.join(REPO, r.source_path), "rb").read()).hexdigest() == r.source_sha256
    assert int(agg[agg.dataset == "screened_census_species"].n_pi_total.iloc[0]) == 192
    assert float(agg[agg.dataset == "screened_census_species"].fraction_le_cap.iloc[0]) == 1.0

    # 6. Prediction table presence and biological caveat strings.
    pred = pd.read_csv(os.path.join(OUT, "stage1_testable_predictions.tsv"), sep="\t")
    required_pred_cols = {"prediction", "discriminating_observation", "falsification_condition",
                          "operational_estimand", "sampling_matching_rule",
                          "uncertainty_procedure", "decision_threshold"}
    assert len(pred) == 5 and required_pred_cols.issubset(pred.columns)
    for c in required_pred_cols:
        assert pred[c].astype(str).str.len().min() > 20, c
    assert "not" in pred.loc[pred.id == "P1_orientation_persistence", "current_evidence_status"].iloc[0].lower()
    p3 = pred.loc[pred.id == "P3_gc_composition_joint_constraint"].iloc[0]
    assert ("W->S" in p3.prediction or "W→S" in p3.prediction) and "negative S->W" not in p3.prediction
    # quantitative analysis-plan relationships (not just column presence/text)
    plan_q = pd.read_csv(os.path.join(OUT, "stage1_plan_quantitative_checks.tsv"), sep="\t").set_index("id")
    power = pd.read_csv(os.path.join(OUT, "stage1_persistence_power.tsv"), sep="\t")
    cm = json.load(open(os.path.join(OUT, "stage1_context_metrics.json")))
    g_cap = float(plan_q.loc["P1_transmission_estimand", "threshold"])
    base_m = gm.GeneralModel(4.608702686559481e-9, 7.87e-6, 0.178)
    assert abs(g_cap - brentq(lambda gg: base_m.static_total(gg)-TARGET, 0.0, 0.5,
                              xtol=1e-14, rtol=1e-13)) < 1e-10
    assert abs(g_cap - cm["g_static_cap_baseline"]) < 1e-12
    assert base_m.static_total(0.0131) > TARGET
    assert abs(base_m.static_total(0.0131) - cm["T_static_at_0_0131"]) < 1e-12
    assert "(n_G-n_C)/(2*n_total)" in plan_q.loc["P1_transmission_estimand", "formula"]
    p1_text = pred.loc[pred.id == "P1_orientation_persistence"].iloc[0]
    assert "(n_G - n_C)/(2 n_total)" in p1_text.operational_estimand
    assert f"{g_cap:.6f}" in p1_text.decision_threshold
    # P1 power feasibility: exact balanced one-sided Clopper-Pearson bounds
    p1pow = pd.read_csv(os.path.join(OUT, "stage1_p1_power.tsv"), sep="\t")
    p1map = dict(zip(p1pow.n_balanced, p1pow.one_sided_95_upper_b_at_balance))
    assert abs(p1map[30] - 0.16110733839) < 1e-9
    assert abs(p1map[300] - 0.0489912452912) < 1e-10
    assert p1map[3778] <= g_cap and p1map[300] > 0.048
    assert "pilot" in p1_text.sampling_matching_rule.lower() and "3778" in p1_text.sampling_matching_rule
    assert "0.1611" in p1_text.sampling_matching_rule
    assert "not an adequately powered design" in p1_text.sampling_matching_rule
    assert "event-wise cancellation" in p1_text.decision_threshold
    assert "persistent site/orientation heterogeneity" in p1_text.decision_threshold
    assert "0.005" not in p1_text.decision_threshold
    assert "opposite orientations have opposite signs with orientation-averaged" not in p1_text.decision_threshold
    assert "0.021331" in p1_text.decision_threshold and "0.501094" in p1_text.decision_threshold
    assert "does NOT establish exact cancellation" in p1_text.decision_threshold
    assert "predicts high-census T~0.501094" not in p1_text.decision_threshold
    assert abs(base_m.static_total(0.01) - 0.021331061087363292) < 1e-10
    assert abs(base_m.static_total(0.0) - 0.5010942339296804) < 1e-10
    assert abs(float(cm["T_static_at_0_01"]) - base_m.static_total(0.01)) < 1e-12
    assert abs(float(cm["T_static_at_0"]) - base_m.static_total(0.0)) < 1e-12
    assert "P1_subthreshold_vs_cancellation" in plan_q.index
    p1sub = plan_q.loc["P1_subthreshold_vs_cancellation", "note"]
    assert "T_inf(g=0.01)" in p1sub and "does NOT establish exact cancellation" in p1sub
    ppmap = p1pow.set_index("n_balanced")
    assert abs(float(ppmap.loc[3778,"power_at_true_b_zero"]) - 0.012980169) < 1e-6
    assert float(ppmap.loc[11738,"power_at_true_b_zero"]) >= 0.8
    assert int(ppmap.loc[11738,"max_abs_half_deviation_accepted"]) == 69
    assert int(ppmap.loc[11738,"max_abs_count_difference_accepted"]) == 138
    assert float(ppmap.loc[14858,"power_at_true_b_zero"]) >= 0.9
    assert int(ppmap.loc[14858,"max_abs_half_deviation_accepted"]) == 100
    assert int(ppmap.loc[14858,"max_abs_count_difference_accepted"]) == 200
    c80 = 11738 // 2
    p_misread = float(binom_dist.cdf(c80 + 34, 11738, 0.5) - binom_dist.cdf(c80 - 34 - 1, 11738, 0.5))
    assert abs(p_misread - 0.47578991422799355) < 1e-10
    assert "|n_G-n_C|<=138" in p1_text.sampling_matching_rule.replace(" ","")
    assert "47.58%" in p1_text.sampling_matching_rule
    assert "|n_G-n/2|" in p1_text.decision_threshold
    # P4 exposure feasibility: N >= -ln(0.05)/lambda; largest required > 1e8
    import math as _math
    for r in power.itertuples():
        assert abs(r.required_site_generations_95_zero_switch - (-_math.log(0.05)/r.lambda_rate)) < 1e-3 * r.required_site_generations_95_zero_switch
        assert bool(r.cannot_resolve_with_3gen_1e4) is True
    assert power.required_site_generations_95_zero_switch.max() > 1e10
    assert power[power.label == "grid_g0.178_max"].required_site_generations_95_zero_switch.iloc[0] > 1.14e8
    p4_text = pred.loc[pred.id == "P4_within_class_parameter_threshold"].iloc[0]
    assert "1.15e8" in p4_text.sampling_matching_rule and "1.54e10" in p4_text.sampling_matching_rule
    assert "5.11e10" in p4_text.sampling_matching_rule and "5.8646e-11" in p4_text.sampling_matching_rule
    assert "3.0e-4" in p4_text.sampling_matching_rule
    assert "5.8646e-11" in p4_text.prediction and "outside that grid range" in p4_text.prediction
    assert "only for the two switching-grid magnitudes" in p4_text.decision_threshold
    p014 = power.set_index("label").loc["baseline_g0.014_root"]
    assert abs(float(p014.lambda_rate) - 5.864613738632164e-11) < 1e-20
    assert abs(float(p014.required_site_generations_95_zero_switch) - 51081493292.9) < 1e3
    assert abs(float(cm["p4_baseline_g0_014_required_exposures"]) - 51081493292.9) < 1e3
    assert "EXCEEDS lambda_max" in p4_text.decision_threshold
    assert "supports switching compatibility, not exclusion" in p4_text.decision_threshold
    assert "excludes compatibility with the proposed low-plateau mechanism" in p4_text.decision_threshold
    assert "excludes excessive switching" not in p4_text.decision_threshold
    assert "excludes excessive switching" not in plan_q.loc["P4_persistence_exposure", "note"]
    assert "excludes compatibility with the proposed low-plateau mechanism" in plan_q.loc["P4_persistence_exposure", "note"]
    assert "unresolved" in p4_text.decision_threshold.lower()
    assert "5.129e-6" in p4_text.operational_estimand
    assert "regardless of N" in p4_text.decision_threshold
    assert "never to lower-bound exclusion when switches are observed" in p4_text.decision_threshold
    assert "only to zero-switch" in p4_text.decision_threshold.lower()
    assert "exposure minimum applies only to zero-switch" in plan_q.loc["P4_persistence_exposure", "note"]
    assert "regardless of N" in plan_q.loc["P4_persistence_exposure", "note"]
    from scipy.stats import chi2 as _chi2
    lam_one = 0.5*float(_chi2.ppf(0.05, 2))/1e4
    assert abs(lam_one - 5.129329438755053e-06) < 1e-12
    assert np.allclose(power["single_switch_N1e4_lower95"], lam_one, rtol=1e-12)
    assert bool(power["single_switch_N1e4_exceeds_cap"].all())
    assert lam_one > float(power["lambda_rate"].max())
    assert abs(lam_one/float(power["lambda_rate"].max()) - 196.4793896229) < 1e-6
    # P2 matched joint-likelihood profile (no elasticity-ratio conversion)
    p2_inv = pd.read_csv(os.path.join(OUT, "stage1_p2_static_monotonicity.tsv"), sep="\t")
    assert float(p2_inv.rel_error.max()) < 1e-10
    assert set(p2_inv.check_scope.unique()) == {"structural_monotonicity_only_not_joint_inference_validation"}
    assert "P2_matched_joint_likelihood" in plan_q.index
    assert "P2_diversity_opportunity_conversion" not in plan_q.index
    p2_text = pred.loc[pred.id == "P2_copying_vs_mutation_asymmetry"].iloc[0]
    assert "joint profile likelihood" in p2_text.operational_estimand.lower() or "joint likelihood profile" in p2_text.operational_estimand.lower()
    assert "no slope-to-transmission ratio conversion" in p2_text.decision_threshold.lower()
    assert "TWO SEPARATE mutation-only nulls (no copying)" in p2_text.operational_estimand
    assert "null A" in p2_text.decision_threshold and "null B" in p2_text.decision_threshold
    assert "at observed GC 0.386-0.457" in p2_text.operational_estimand
    assert "eta=-0.228 to -0.086" in p2_text.operational_estimand
    assert "NOT mutation-only" in p2_text.operational_estimand
    assert "-551.06 to -35.17" in p2_text.operational_estimand
    assert "not joint-inference validation" in p2_text.decision_threshold
    assert "not joint-inference validation" in p2_text.uncertainty_procedure
    assert "joint profile likelihood over eta and g for each null separately" not in p2_text.uncertainty_procedure
    assert "fixed/free parameters are model-specific" in p2_text.uncertainty_procedure
    assert "null A symmetric mutation-only fixes eta=0 and g=0" in p2_text.uncertainty_procedure
    assert "null B mutation-only matched-class-frequency null fixes g=0" in p2_text.uncertainty_procedure
    assert "estimates/profiles eta only" in p2_text.uncertainty_procedure
    assert "copying alternative has g free" in p2_text.uncertainty_procedure
    assert "only when both are identifiable" in p2_text.uncertainty_procedure
    roles = pd.read_csv(os.path.join(OUT, "stage1_p2_parameter_roles.tsv"), sep="	").set_index("alternative")
    assert len(roles) == 3
    assert roles.loc["null_A_symmetric_mutation_only","free_parameters"] == "none"
    assert roles.loc["null_A_symmetric_mutation_only","fixed_parameters"] == "eta=0; g=0 (no copying)"
    assert roles.loc["null_B_mutation_only_matched_class_frequency","fixed_parameters"] == "g=0 (no copying)"
    assert "eta only" in roles.loc["null_B_mutation_only_matched_class_frequency","free_parameters"]
    assert "g (profile likelihood and 95% CI)" in roles.loc["copying_alternative","free_parameters"]
    est_b = roles.loc["null_B_mutation_only_matched_class_frequency","estimand"]
    assert "general bound T=0.5+p(1-p)>=0.5" in est_b
    assert "T=0.501094" in est_b and "T=0.737-0.748>0.7" in est_b
    assert "T=0.5+p(1-p)>0.7;" not in est_b
    assert "g_eq" not in p2_text.operational_estimand and "beta_model" not in p2_text.decision_threshold
    # Cross-artifact consistency guards against plan-level contradictions.
    def _flat(txt):
        return " ".join(txt.split())
    docs_txt = _flat(open(os.path.join(REPO, "docs/biological-plateau-stage1.md")).read())
    readme_txt = _flat(open(os.path.join(OUT, "README.md")).read())
    design_txt = _flat(json.dumps(json.load(open(os.path.join(OUT, "stage1_design.json")))))
    disc_path = os.path.join(REPO, ".pi/dialectic/runs/d-20261229T121003-2056f532/discoveries/stage-1.md")
    disc_txt = _flat(open(disc_path).read())
    # Coupling conversion, generator specification and lambda evidence basis.
    T_ex = 0.00328446
    beta_allow = 1e-6/(T_ex*math.log(10))
    assert abs(beta_allow - 0.0001322270576908386) < 1e-12
    assert "diversity-slope allowance in T" in docs_txt
    assert "1e-6/(T ln 10)" in docs_txt and "1.32e-4 at T=0.00328446" in docs_txt
    assert "1e-6 per decade in beta" not in docs_txt
    assert "3e-6 diversity allowance in T" in readme_txt and "1e-6/(T ln 10)" in readme_txt
    assert "1e-6/(T ln 10)" in design_txt and "1.32e-4" in design_txt
    assert "1e-6/(T ln 10)" in disc_txt
    assert "L(p^2)-2pLp" in docs_txt and "partial_p^2" not in docs_txt
    assert "L_sigma v" in docs_txt and "variance" in docs_txt.lower()
    ranges_df = pd.read_csv(os.path.join(OUT, "stage1_parameter_ranges.tsv"), sep="\t").set_index("parameter")
    assert "model-derived rate scale 2 U g p (not an empirical bound)" in str(ranges_df.loc["lambda","evidence_basis"])
    assert "bounded empirically" not in str(ranges_df.loc["lambda","evidence_basis"])
    rob_text = open(os.path.join(OUT, "robustness.py")).read()
    assert "model-derived rate scale 2 U g p (not an empirical bound)" in rob_text
    assert "bounded empirically" not in rob_text
    assert "not an empirical bound" in docs_txt
    assert "not an empirical bound" in design_txt
    assert "not an empirical bound" in disc_txt
    assert "T=0.5+p(1-p)>=0.5" in docs_txt and "T=0.5+p(1-p)>=0.5" in readme_txt
    assert "T=0.5+p(1-p)>=0.5" in design_txt and "T=0.5+p(1-p)>=0.5" in disc_txt
    altlow = pd.read_csv(os.path.join(OUT, "stage1_matched_alternatives.tsv"), sep="\t").set_index("alternative")
    assert "T=0.5+p(1-p)=0.737-0.748>0.7" in str(altlow.loc["mutation_only_observed_gc_low","distinction"])
    assert "T=0.5+p(1-p)=0.737-0.748>0.7" in str(altlow.loc["mutation_only_observed_gc_high","distinction"])
    assert "mutation-only model (no copying) requires" in docs_txt
    assert "0.737–0.748" in docs_txt and "copying-required range" in docs_txt
    assert "Mutation-only (no copying) at observed GC" in readme_txt
    assert "observed GC 0.386-0.457 eta=2p-1=-0.228..-0.086" in design_txt
    assert "requires copying and is NOT mutation-only" in disc_txt
    assert "persistent site/orientation heterogeneity" in docs_txt.lower()
    assert "event-wise cancellation" in docs_txt.lower()
    assert "|b_site|<0.005" not in docs_txt
    assert "opposite orientations have opposite signs with orientation-averaged" not in (docs_txt + readme_txt + design_txt + disc_txt + p1_text.decision_threshold)
    assert "5.129e-6" in docs_txt and "5.129e-6" in readme_txt and "5.129e-6" in design_txt and "5.129e-6" in disc_txt
    assert "zero-switch exposure minimum applies only" in docs_txt
    assert "never to lower-bound exclusion when switches are observed" in docs_txt
    assert "0.021331" in docs_txt and "0.021331" in readme_txt and "0.021331" in design_txt and "0.021331" in disc_txt
    assert "does not establish exact cancellation" in docs_txt.lower()
    assert "does not establish exact cancellation" in readme_txt.lower()
    assert "does not establish exact cancellation" in design_txt.lower()
    assert "does not establish exact cancellation" in disc_txt.lower()
    assert "stage1_p2_parameter_roles.tsv" in docs_txt or "stage1_p2_parameter_roles.tsv" in readme_txt
    assert "null a" in readme_txt.lower() and "eta=0 and g=0" in readme_txt.lower()
    assert "roles" in design_txt.lower() or "free" in design_txt.lower()
    assert "714.2400555" in docs_txt or "714.240" in docs_txt
    assert "1494.2278429" in docs_txt or "1494.228" in docs_txt
    assert "1000x/10000x" in docs_txt.lower() or "1000×/10000×" in docs_txt
    assert "|n_G-n_C|<=138" in docs_txt.replace(" ","")
    assert "47.58%" in docs_txt
    assert "5.8646e-11" in docs_txt and "5.11e10" in docs_txt
    assert "only for the two switching-grid magnitudes" in docs_txt
    assert "Nc≤10^10" in readme_txt and "Nc≤10^10.5" in readme_txt
    assert "|n_G-n_C|<=138" in readme_txt.replace(" ","")
    assert "47.58%" in readme_txt
    assert "714.240" in design_txt and "1494.228" in design_txt
    assert "5.8646e-11" in design_txt and "5.11e10" in design_txt
    assert "|n_G-n_C|<=138" in design_txt.replace(" ","")
    assert "714.240" in disc_txt or "714.24" in disc_txt
    assert "1494.228" in disc_txt or "1494.23" in disc_txt
    assert "5.8646e-11" in disc_txt and "5.11e10" in disc_txt
    assert "|n_G-n_C|<=138" in disc_txt.replace(" ","")
    p5 = pred.loc[pred.id == "P5_gc_conserving_component"].iloc[0]
    assert "0.0005" in p5.decision_threshold and "0.003448" in p5.decision_threshold
    assert "at least 0.01" not in p5.decision_threshold
    tser = pd.read_csv(os.path.join(OUT, "stage1_aggregate_observations.tsv"), sep="\t")
    scr = pd.read_csv(os.path.join(REPO, "results/vgp500/v1/swdef_audit/figure_data_species.tsv"), sep="\t")
    scr = scr[(scr["has_census"] == True) & (scr["flag"] == 0)]  # noqa: E712
    maxdef = float((pd.to_numeric(scr["pi_total"], errors="coerce") - pd.to_numeric(scr["pi_co"], errors="coerce")).mean())
    assert abs(maxdef - cm["max_possible_mean_deficit"]) < 1e-12 if "max_possible_mean_deficit" in cm else abs(maxdef - cm["max_possible_mean_deficit"]) < 1e-12
    assert cm["p5_deficit_threshold"] < maxdef and cm["p5_deficit_threshold"] == 0.0005
    # R figure data filter guard and context figure non-trivial size
    rtxt = open(os.path.join(OUT, "plot_stage1.R")).read()
    assert 'tolower(trimws(as.character(obs$has_census))) == "true"' in rtxt
    assert "stopifnot(nrow(obs) == 192)" in rtxt and "stopifnot(length(obsv) == 192)" in rtxt
    assert 'mutation_only_observed_gc_low="Mutation-only (obs GC low)"' in rtxt
    assert 'mutation_only_observed_gc_high="Mutation-only (obs GC high)"' in rtxt
    assert "stopifnot(nrow(altx) == 7" in rtxt
    assert "!anyNA(altx$alt_short)" in rtxt
    assert "all(table(altx$alt_short) > 0)" in rtxt
    assert "any(abs(altx$high_census_T - 0.737004) < 1e-5)" in rtxt
    assert "any(abs(altx$high_census_T - 0.748151) < 1e-5)" in rtxt
    assert os.path.getsize(os.path.join(OUT, "figures", "fig_stage1_context.png")) > 100000
    # coupling summary consistency
    bm = json.load(open(os.path.join(OUT, "stage1_baseline_metrics.json")))
    assert bm["statuses_unchanged_at_scale_100"] is True
    assert bm["n_status_changes_at_scale_1000"] == 5
    assert "not proof of independence" in bm["coupling_assumption"]

    out = dict(
        all_validations_passed=True,
        max_generalized_vs_stage6_diff=max_model_diff,
        max_class_drift_equilibrium_residual=max_drift_resid,
        linear_interp_status_matches_cubic=True,
        critical_scale_checks=len(crit_checks),
        parameter_grid_combinations=int(len(grid)),
        pstar_min=float(grid.pstar.min()), pstar_max=float(grid.pstar.max()),
        composition_all_above_observed_gc=True,
        matched_alternative_checks=True,
        orientation_checks=True,
        aggregate_source_hashes_verified=True,
        benchmark_screened_below_cap=192,
        benchmark_target_range_below_cap_count=33,
        eta_grid_min=float(comp.required_eta_to_hold_observed_mid.min()),
        eta_grid_max=float(comp.required_eta_to_hold_observed_mid.max()),
        prediction_count=int(len(pred)),
        p1_g_cap_baseline=float(g_cap),
        p1_static_T_at_0_0131=float(base_m.static_total(0.0131)),
        p1_static_T_at_0_01=float(base_m.static_total(0.01)),
        p1_static_T_at_0=float(base_m.static_total(0.0)),
        p1_pilot_upper_b=float(p1map[30]),
        p1_n300_upper_b=float(p1map[300]),
        p1_required_balanced_n=3778,
        p1_required_balanced_upper_b=float(p1map[3778]),
        p1_power_at_true_zero_b_3778=float(ppmap.loc[3778,"power_at_true_b_zero"]),
        p1_power80_n=11738, p1_power90_n=14858,
        p1_power80_max_half_deviation=69, p1_power80_max_count_difference=138,
        p1_power80_if_countdiff_69_misread=float(p_misread),
        p4_baseline_g0_014_root_lambda=float(p014.lambda_rate),
        p4_baseline_g0_014_required_exposures=float(p014.required_site_generations_95_zero_switch),
        p2_static_monotonicity_max_rel_error=float(p2_inv.rel_error.max()),
        p2_mutation_only_observed_gc_eta_min=float(cm["mutation_only_observed_gc_eta_min"]),
        p2_mutation_only_observed_gc_eta_max=float(cm["mutation_only_observed_gc_eta_max"]),
        p4_single_switch_N1e4_lower95=float(cm["p4_single_switch_N1e4_lower95"]),
        p4_single_switch_N1e4_ratio_to_max_cap=float(cm["p4_single_switch_N1e4_ratio_to_max_cap"]),
        p4_min_required_exposures=float(power.required_site_generations_95_zero_switch.min()),
        p4_max_required_exposures=float(power.required_site_generations_95_zero_switch.max()),
        p5_threshold=float(cm["p5_deficit_threshold"]),
        p5_max_possible_mean_deficit=float(maxdef),
    )
    json.dump(out, open(os.path.join(OUT, "stage1_validation.json"), "w"), indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
