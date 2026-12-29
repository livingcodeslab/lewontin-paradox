#!/usr/bin/env python3
"""Coarse orientation, GC-composition, benchmark-compatible aggregate context and testable plan."""
from __future__ import annotations
import os, json, hashlib, math, sys
import numpy as np, pandas as pd
from scipy.optimize import brentq
from scipy.stats import beta as beta_dist
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
from model import GeneralModel, TARGET as MODEL_TARGET

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = HERE
TARGET = 0.01643


def main():
    # 1. Orientation persistence versus event-wise cancellation (Stage 5 audited table)
    ori = pd.read_csv(os.path.join(REPO, "analysis", "molecular_origins_stage5",
                                   "stage5_orientation.tsv"), sep="\t")
    idx_lo = int((ori.Nc - 1e8).abs().idxmin())
    idx_hi = int((ori.Nc - 1e13).abs().idxmin())
    keep = ori.loc[[idx_lo, idx_hi]].copy()
    rows = []
    for _, r in keep.iterrows():
        for mode, col in [("within_site_persistent", "total_within_site_average"),
                          ("eventwise_orientation_average", "total_eventwise_orientation_average"),
                          ("pooled_frequency", "total_pooled_frequency_diversity")]:
            val = float(r[col])
            rows.append(dict(Nc=float(r.Nc), mode=mode, total_diversity=val,
                             T_le_cap=bool(val <= TARGET),
                             below_cap_margin=TARGET - val))
    odf = pd.DataFrame(rows)
    odf.to_csv(os.path.join(OUT, "stage1_orientation_check.tsv"), sep="\t",
               index=False, float_format="%.12g")

    # 2. Benchmark-compatible aggregate observations: swdef_audit species summaries
    # (core-masked pi_total from figure_data_species.tsv, not indel-inclusive summaries).
    rel = "results/vgp500/v1/swdef_audit/figure_data_species.tsv"
    path = os.path.join(REPO, rel)
    d = pd.read_csv(path, sep="\t")
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
    screened = d[(d["has_census"] == True) & (d["flag"] == 0)].copy()  # noqa: E712
    target_range = screened[(screened["nc"] >= 1e8) & (screened["nc"] <= 1e13)].copy()
    def summ(frame, label, definition):
        v = pd.to_numeric(frame["pi_total"], errors="coerce").dropna()
        return dict(dataset=label, source_path=rel, source_sha256=sha,
                    filter_definition=definition, n_rows=int(len(frame)),
                    n_pi_total=int(len(v)), pi_total_min=float(v.min()),
                    pi_total_median=float(v.median()), pi_total_max=float(v.max()),
                    fraction_le_cap=float((v <= TARGET).mean()),
                    target_range_n=int(len(target_range)),
                    target_range_fraction_le_cap=float((pd.to_numeric(target_range["pi_total"], errors="coerce").dropna() <= TARGET).mean()),
                    definition="benchmark-compatible core-masked species summaries from figure_data_species.tsv; not a model fit")
    adf = pd.DataFrame([
        summ(screened, "screened_census_species", "has_census == True and flag == 0"),
        summ(target_range, "screened_target_census_range", "has_census == True and flag == 0 and 1e8 <= nc <= 1e13"),
    ])
    adf.to_csv(os.path.join(OUT, "stage1_aggregate_observations.tsv"), sep="\t",
               index=False, float_format="%.12g")


    # Quantitative plan conversions / feasibility calculations
    base_m = GeneralModel(4.608702686559481e-9, 7.87e-6, 0.178)
    g_cap = float(brentq(lambda gg: base_m.static_total(gg)-TARGET, 0.0, 0.5,
                         xtol=1e-14, rtol=1e-13))
    T_at_0131 = float(base_m.static_total(0.0131))
    def pico(m, g):
        p = m.pstar; v = m._static_v(g)
        return 0.5*(1-p)**2 + 2*p*p*v*(1-v)
    # P1 balanced exact one-sided binomial upper bound (Clopper-Pearson)
    p1_power_rows = []
    for n_bal in (30, 300, 3778):
        xg = n_bal // 2; xc = n_bal - xg
        pu = float(beta_dist.ppf(0.95, xg + 1, xc))
        p1_power_rows.append(dict(n_balanced=n_bal, n_G=xg, n_C=xc,
                                  one_sided_95_upper_b=pu - 0.5,
                                  threshold_b=g_cap,
                                  can_exclude_threshold=bool((pu - 0.5) <= g_cap)))
    p1_n_required = None; p1_b_required = None
    for n_bal in range(2, 10000, 2):
        xg = n_bal // 2; xc = n_bal - xg
        bup = float(beta_dist.ppf(0.95, xg + 1, xc)) - 0.5
        if bup <= g_cap:
            p1_n_required = n_bal; p1_b_required = bup; break
    p1_power_df = pd.DataFrame(p1_power_rows)
    p1_power_df.to_csv(os.path.join(OUT, "stage1_p1_power.tsv"), sep="\t",
                       index=False, float_format="%.12g")
    assert p1_n_required == 3778 and p1_b_required is not None and p1_b_required <= g_cap
    assert float(p1_power_df.loc[p1_power_df.n_balanced == 30, "one_sided_95_upper_b"].iloc[0]) > 0.16
    assert float(p1_power_df.loc[p1_power_df.n_balanced == 300, "one_sided_95_upper_b"].iloc[0]) > 0.048
    # P2 nonlinear? Use matched joint-likelihood profile/inversion validation on static model map:
    p2_inv_rows = []
    for g_true in (0.0135100131929, 0.014, 0.05, 0.178):
        val = pico(base_m, g_true)
        g_rec = float(brentq(lambda gg: pico(base_m, gg) - val, 0.0, 0.5,
                             xtol=1e-14, rtol=1e-13))
        p2_inv_rows.append(dict(g_true=g_true, pico_static=val, g_recovered=g_rec,
                                rel_error=abs(g_rec-g_true)/g_true,
                                monotone_inversion=bool(g_rec < 0.5)))
    p2_inv_df = pd.DataFrame(p2_inv_rows)
    p2_inv_df.to_csv(os.path.join(OUT, "stage1_p2_inversion_validation.tsv"), sep="\t",
                     index=False, float_format="%.12g")
    p2_inversion_max_rel = float(p2_inv_df.rel_error.max())
    assert p2_inversion_max_rel < 1e-10
    mean_total = float(pd.to_numeric(screened["pi_total"], errors="coerce").mean())
    mean_co = float(pd.to_numeric(screened["pi_co"], errors="coerce").mean())
    mean_ch = float(pd.to_numeric(screened["pi_ch"], errors="coerce").mean())
    max_possible_mean_deficit = float((pd.to_numeric(screened["pi_total"], errors="coerce") -
                                       pd.to_numeric(screened["pi_co"], errors="coerce")).mean())
    p5_threshold = 0.0005
    # Persistence power: zero-event 95% upper bound lambda_upper = -ln(0.05)/N_exposures
    z95 = -math.log(0.05)
    grid_df = pd.read_csv(os.path.join(OUT, "stage1_parameter_grid.tsv"), sep="\t")
    rate_specs = [
        ("baseline_g0.05_root", float(base_m.lambda_max(0.05, n=128))),
        ("baseline_g0.178_root", float(base_m.lambda_max(0.178, n=128))),
        ("grid_g0.05_min", float(grid_df["lambda_max_g0.05"].min())),
        ("grid_g0.05_max", float(grid_df["lambda_max_g0.05"].max())),
        ("grid_g0.178_min", float(grid_df["lambda_max_g0.178"].min())),
        ("grid_g0.178_max", float(grid_df["lambda_max_g0.178"].max())),
    ]
    power_rows = []
    for label, rate in rate_specs:
        req = z95 / rate
        power_rows.append(dict(label=label, lambda_rate=rate,
                               required_site_generations_95_zero_switch=req,
                               log10_required=math.log10(req),
                               three_gen_1e4_exposures_upper_bound=z95/1e4,
                               cannot_resolve_with_3gen_1e4=(req > 1e4)))
    pd.DataFrame(power_rows).to_csv(os.path.join(OUT, "stage1_persistence_power.tsv"),
                                    sep="\t", index=False, float_format="%.12g")
    eta_grid_vals = [GeneralModel(mu, U, delta).mutation_asymmetry_eta_for_p(0.5*(0.386+0.457))
                     for delta in [0.08,0.09,0.176,0.178,0.18,0.28]
                     for mu in [3.2532279809856056e-9,4.608702686559481e-9,5.91050439148e-9,7.97e-9,1.17e-8]
                     for U in [7e-6,7.87e-6,8.75e-6]]
    eta_grid_min = float(min(eta_grid_vals)); eta_grid_max = float(max(eta_grid_vals))
    plan_q = pd.DataFrame([
        dict(id="P1_transmission_estimand", quantity="b_site", formula="(n_G-n_C)/(2*n_total)",
             threshold=g_cap, note=f"baseline static cap threshold g_cap={g_cap:.12g}; g=0.0131 gives static T={T_at_0131:.12g} > cap"),
        dict(id="P1_power_balanced", quantity="balanced_transmissions_required_for_95_upper_bound",
             formula="BetaInv(0.95;n/2+1,n/2)-1/2 <= g_cap", threshold=float(p1_n_required),
             note=f"pilot n=30 upper bound {float(p1_power_df.loc[p1_power_df.n_balanced==30,'one_sided_95_upper_b'].iloc[0]):.6g} pilot-only; n=300 bound {float(p1_power_df.loc[p1_power_df.n_balanced==300,'one_sided_95_upper_b'].iloc[0]):.6g}; n={p1_n_required} bound {p1_b_required:.6g} <= g_cap"),
        dict(id="P2_matched_joint_likelihood", quantity="profile_likelihood_g",
             formula="argmax_g L_joint(p,GC,T,pi_co | matched covariates)", threshold=g_cap,
             note=f"no elasticity-ratio conversion; beta_obs descriptive only; static-map nonlinear inversion max rel error {p2_inversion_max_rel:.3g}; require synthetic recovery calibration before empirical use"),
        dict(id="P3_composition_eta_grid", quantity="required_eta_observed_gc_mid",
             formula="2*p_mid-1-(3*U*delta/mu)*p_mid*(1-p_mid)",
             threshold=-1.0,
             note=f"grid range [{eta_grid_min:.12g}, {eta_grid_max:.12g}] all < -1"),
        dict(id="P4_persistence_exposure", quantity="required_site_generation_exposures_95_zero_switch",
             formula="-ln(0.05)/lambda", threshold=float(max(r['lambda_rate'] for r in power_rows)),
             note=f"largest required exposure {max(r['required_site_generations_95_zero_switch'] for r in power_rows):.6g} for smallest grid lambda_max; 3-gen/1e4 exposures has zero-switch upper bound {z95/1e4:.3g} and cannot test lambda ~1e-8. Decision direction: lower 95% bound lambda > lambda_max excludes excessive-switching scenario; upper 95% bound < lambda_max is compatible support, not an exclusion; CI covering or insufficient exposure is unresolved; g rejection requires upper bound |g|<g_cap, support requires lower bound >=g_cap."),
        dict(id="P5_sample_scale_deficit", quantity="max_possible_mean_conditional_deficit",
             formula="mean(pi_total-pi_co)", threshold=p5_threshold,
             note=f"sample means pi_total={mean_total:.6g}, pi_co={mean_co:.6g}, pi_ch={mean_ch:.6g}, max_possible_mean_deficit={max_possible_mean_deficit:.6g}; threshold {p5_threshold} is feasible")
    ])
    plan_q.to_csv(os.path.join(OUT, "stage1_plan_quantitative_checks.tsv"),
                  sep="\t", index=False, float_format="%.12g")
    assert g_cap > 0.013 and T_at_0131 > TARGET
    assert max_possible_mean_deficit < 0.01 and p5_threshold < max_possible_mean_deficit
    assert max(r['required_site_generations_95_zero_switch'] for r in power_rows) > 1e8
    assert z95/1e4 > 1e-4

    # 3. Testable predictions with operational estimands, sampling/matching, uncertainty and thresholds
    preds = [
        dict(id="P1_orientation_persistence",
             prediction="A low total-diversity plateau from within-S copying bias requires persistent same-sign orientation/site preference; event-wise reverse-complement averaging collapses to W/S-only high-census diversity ~0.501 > 0.01643.",
             discriminating_observation="Within-class transmission excess across reciprocal reverse-complement orientations and multiple sites, with sign persistence across generations.",
             operational_estimand="Site-level transmission-excess estimate b_site = (n_G - n_C)/(2 n_total) at informative G/C conversion or repair events, so that P(G transmitted)=1/2+b_site (no factor-of-two error), estimated separately in both reverse-complement orientations and across generations; secondary estimand is cross-orientation sign concordance.",
             sampling_matching_rule=f"Assay reciprocal reverse-complement constructs or matched strand orientations across >=10 independent sites and at least two genetic backgrounds. The 30-event (15 G/15 C) per-site minimum is pilot-only: one-sided 95% exact upper bound on b_site is 0.1611, far above {g_cap:.6f}; even 300 balanced transmissions give bound 0.0490. An informative single-stratum design requires {p1_n_required} balanced independent transmissions (95% upper bound {p1_b_required:.6f} <= {g_cap:.6f}) before threshold exclusion; stratified/heterogeneous designs require hierarchical beta-binomial power calculation targeting the same per-stratum bound.",
             uncertainty_procedure="Site-stratified exact Clopper-Pearson / beta-binomial hierarchical model with site and orientation random effects; 95% CI by site-block bootstrap; require synthetic power/coverage validation of the hierarchical design before threshold claims.",
             decision_threshold=f"Use baseline static high-census cap threshold b_ref={g_cap:.6f} (not historical any-point 0.0131; g=0.0131 gives static T={T_at_0131:.6g} > cap). A balanced one-sided 95% exact upper bound <= {g_cap:.6f} requires n>={p1_n_required}; if n is smaller (pilot), report upper bound and classify threshold discrimination as unresolved/pilot-only. Reject persistent within-class copying when upper bound on |b_site| < {g_cap:.6f} with adequate n; empirically compatible only if same-sign lower 95% bound exceeds {g_cap:.6f} and sign persists.",
             current_evidence_status="Strand transfer asymmetry exists in yeast; direct persistent within-class b_GC/b_AT transmission is not established.",
             falsification_condition="If reverse-complement orientations are sampled symmetrically with a sign-flipping rule, the model predicts no low plateau; observing a low plateau with fully orientation-averaged copying would falsify this mechanism."),
        dict(id="P2_copying_vs_mutation_asymmetry",
             prediction="Asymmetric class mutation alone cannot generate the low plateau: matching baseline class frequency p*=.9989 requires eta~0.998 (W->S rate near double, S->W near zero) and still gives high-census T~0.5011 > cap; mutation can shift p but not suppress neutral within-class diversity.",
             discriminating_observation="Matched mutation-spectrum asymmetry estimates contrasted with segregation/conversion transmission bias, and conditional GC-conserving diversity vs copying opportunity.",
             operational_estimand="Matched joint likelihood over (class frequency p, GC composition, total diversity T, GC-conserving pi_co) conditioned on census, core mask, recombination/conversion opportunity and mutation-spectrum covariates, comparing the copying model at within-class bias g with a matched mutation-only model (eta). Estimate g and eta by joint likelihood profile; do not convert a diversity-opportunity slope into transmission bias by an elasticity ratio (beta_obs is descriptive only).",
             sampling_matching_rule="Matched mutation-only null uses the same mutational spectrum, class frequency p and covariate distribution as the copying model, with no within-class copying bias; empirical comparison samples climate/clade-matched species with matched core masks, recombination, GC and mutation-spectrum proxies, split into discovery and held-out species sets; use matched simulation-based covariate distributions when computing model-predicted profiles.",
             uncertainty_procedure="Block bootstrap by species and phylogenetic GLS with clade random effects; joint profile likelihood over eta and g; 95% profile CIs calibrated by synthetic recovery/coverage simulations matched to the covariate distribution; sensitivity to clade composition and mask definitions.",
             decision_threshold=f"Mutation-only model is rejected for a joint plateau explanation if no eta in [-1,1] jointly attains T<=0.01643, |beta|<=0.1 and observed GC at 95% confidence. Copying-specific observational support requires the matched copying model to improve held-out joint predictive likelihood/BIC over the matched mutation-only null, the profile 95% CI for g to exclude zero and have lower bound >= {g_cap:.6f}, and the inversion to pass pre-specified synthetic coverage calibration; if calibration fails or CI covers threshold, mark unresolved. No slope-to-transmission ratio conversion is used.",
             current_evidence_status="Mutation spectra are strand/context asymmetric, but direct persistent copying preference is separate and unmeasured.",
             falsification_condition="An admissible mutation-only stationary model simultaneously matching T<=0.01643, |beta|<=0.1 and observed GC composition would falsify the claimed distinction."),
        dict(id="P3_gc_composition_joint_constraint",
             prediction="With symmetric mutation and positive S-over-W copying delta>0, stationary class frequency exceeds 1/2; at calibrated delta=.178,U=7.87e-6,mu=4.61e-9 across parameter ranges p*>0.993, incompatible with observed vertebrate GC 0.386-0.457 below 1/2. Holding p at observed GC requires eta<-1 (negative W->S mutation rate) in all modeled parameter combinations (range approximately -551 to -35).",
             discriminating_observation="Joint predictive comparison of genome-wide GC, total diversity and GC-conserving diversity, with required mutation-asymmetry eta evaluated at observed GC across matched clades/recombination strata.",
             operational_estimand="Joint predictive check of (genome-wide GC fraction p, total diversity T, GC-conserving pi_co) under the parameter grid; required mutation-asymmetry parameter eta(p_obs; delta,mu,U)=2p_obs-1-(3U delta/mu)p_obs(1-p_obs) evaluated at p_obs=0.4215 and across the observed 0.386-0.457 range.",
             sampling_matching_rule="Compare model predictions with clade-stratified aggregate GC and diversity summaries using matched core-mask windows, recombination bins, orientation-controlled substitution spectra and coverage controls; do not fit single species.",
             uncertainty_procedure="Dataset-level and clade-block bootstrap; propagate delta,mu,U and p_obs ranges; report 95% posterior/predictive intervals for GC and joint diversity; sensitivity to spatial restriction fraction and opposing W-biased mutation.",
             decision_threshold="Bare genome-wide equilibrium model is rejected if its 95% predictive interval for GC excludes the observed 0.386-0.457 range (all 90 grid combinations exceed it and every required eta is <-1); rescue requires either focal/spatial restriction, nonequilibrium dynamics or an admissible opposing mutation/conversion flux, with the restriction fraction explicitly estimated.",
             current_evidence_status="Aggregate GC range 0.386-0.457 is from manuscript/charter; minimal bare model predicts near-fixation of S at genome-wide equilibrium.",
             falsification_condition="A genome-wide equilibrium model with admissible nonnegative mutation rates and stated parameter ranges that jointly fits GC and the plateau would resolve this composition objection."),
        dict(id="P4_within_class_parameter_threshold",
             prediction="At calibrated parameters the static high-census cap requires persistent within-S magnitude g above a threshold (0.00785-0.208 across the parameter grid; baseline ~0.014-0.05) and switching lambda below a finite cap (~1.9e-10-2.6e-8 depending on g/parameters).",
             discriminating_observation="Longitudinal/resegregation estimates of persistent within-class transmission excess |g| and sign-flip rate lambda across generations, orientations and genetic backgrounds.",
             operational_estimand="Persistent within-class transmission excess |g| from longitudinal/resegregation or experimental-evolution data, and separately shared sign-flip rate lambda. Short three-generation observations can test persistence of g but cannot resolve lambda~1e-10-1e-8 per generation; the minimum exposure is calculated from zero-event binomial/Poisson bound lambda_95=-ln(0.05)/N_exposures.",
             sampling_matching_rule="Longitudinal pedigrees or experimental populations with reciprocal orientations and matched sites, replicating across at least two genetic backgrounds and >=3 generations for g. For lambda, require independent site-generation exposures N >= -ln(0.05)/lambda_max: ~1.15e8 for the largest grid lambda_max 2.61e-8, ~6.73e8 for the baseline g=.05 root, and ~1.54e10 for the smallest grid 1.94e-10; explicit table stage1_persistence_power.tsv. A 3-generation 1e4-exposure study has zero-switch upper bound 3.0e-4 and cannot test lambda~1e-8; report it as uninformative for lambda.",
             uncertainty_procedure="Hierarchical beta-binomial model for g and Markov sign-switch model with exact/binomial bounds for lambda; 95% CIs by site/generation block bootstrap; for zero observed switches report lambda_upper_95=-ln(.05)/N_exposures, and bound lambda from below/above using likelihood profile only with sufficient exposures.",
             decision_threshold=f"Use baseline static cap threshold g_ref={g_cap:.6f}. For g: reject baseline plateau if 95% upper bound persistent |g|<{g_cap:.6f}; compatible if lower bound >= {g_cap:.6f}; unresolved if CI covers threshold. For switching lambda with cap lambda_max(g) (grid 1.94e-10 to 2.61e-8): evidence that switching is too fast excludes the low-plateau switching scenario only if the 95% lower bound on lambda EXCEEDS lambda_max(g); an upper 95% bound BELOW lambda_max(g) supports switching compatibility, not exclusion; if the CI covers lambda_max(g) or exposures N<-ln(.05)/lambda_max cannot establish an upper bound below lambda_max, the switching rate is unresolved. Requires N>=-ln(.05)/lambda_max for any zero-switch upper-bound claim.",
             current_evidence_status="Required magnitudes ~0.013-0.0135 at baseline are exploratory/unsupported by direct within-class transmission; thermodynamic and repair assays show identity effects but opposing components.",
             falsification_condition="If direct persistent within-class bias is bounded below the required g threshold or switching exceeds the cap across biologically relevant taxa, the copy-bias plateau mechanism is excluded."),
        dict(id="P5_gc_conserving_component",
             prediction="The plateau is a reduction of GC-conserving within-class diversity Q_S; W/S class heterozygosity alone is tiny (~0.0022), so models or observations that suppress only W/S heterozygosity cannot produce the observed total plateau.",
             discriminating_observation="Component-resolved GC-conserving diversity and census elasticity conditional on total diversity, class frequency, recombination/conversion opportunity, GC and mask against genealogy-conditioned neutral null.",
             operational_estimand="Component-specific pi_co and its census elasticity beta_co = d log pi_co / d log Nc conditional on total pi, class frequency p, recombination/conversion opportunity, GC and mask; test residual conditional deficit relative to the genealogy-conditioned neutral null at matched total diversity.",
             sampling_matching_rule="Use the 192 screened census-bearing species (and independent held-out clades) with matched core masks and sufficient local-neighbour/recombination coverage; compare total, W/S and GC-conserving components at matched census and opportunity bins; include linked-selection/demography competitor models; report observed mean pi_total=0.004237, mean pi_co=0.000789 and maximum possible mean conditional deficit mean(pi_total-pi_co)=0.003448.",
             uncertainty_procedure="Species-block and clade bootstrap; phylogenetic GLS/PGLS with measurement-error covariances; simultaneous 95% confidence bands over Nc and sensitivity to mask and pair construction; pre-register primary species set.",
             decision_threshold="Support an empirical GC-conserving suppression signal only if the 95% CI of the conditional pi_co deficit excludes zero and its absolute reduction is at least 0.0005 at matched total diversity (feasible: below the sample maximum possible mean deficit 0.003448 and comparable to mean observed pi_co 0.000789; the earlier 0.01 threshold was infeasible); fail to find a deficit if the 95% CI includes 0, and reject copying-bias attribution if the matched linked-selection/demographic null explains it.",
             current_evidence_status="Prior dialectic found persistent conditional GC-conserving undercoverage; this is an empirical test target, not established as copying.",
             falsification_condition="If total diversity is reduced while GC-conserving identity diversity remains at neutral high-census saturation, within-class copying bias cannot be the explanation."),
    ]
    pd.DataFrame(preds).to_csv(os.path.join(OUT, "stage1_testable_predictions.tsv"),
                               sep="\t", index=False)
    summary = dict(
        orientation_rows=len(odf), aggregate_rows=len(adf), predictions=len(preds),
        orientation_modes=odf["mode"].unique().tolist(),
        benchmark_screened_n=int(len(screened)),
        benchmark_screened_below_cap=int((pd.to_numeric(screened["pi_total"], errors="coerce").dropna() <= TARGET).sum()),
        benchmark_target_range_n=int(len(target_range)),
        benchmark_target_range_below_cap=int((pd.to_numeric(target_range["pi_total"], errors="coerce").dropna() <= TARGET).sum()),
        g_static_cap_baseline=float(g_cap),
        T_static_at_0_0131=float(T_at_0131),
        p1_pilot_n=30,
        p1_pilot_upper_b=float(p1_power_df.loc[p1_power_df.n_balanced==30,'one_sided_95_upper_b'].iloc[0]),
        p1_n300_upper_b=float(p1_power_df.loc[p1_power_df.n_balanced==300,'one_sided_95_upper_b'].iloc[0]),
        p1_required_balanced_n=int(p1_n_required),
        p1_required_balanced_upper_b=float(p1_b_required),
        p2_inversion_max_rel_error=p2_inversion_max_rel,
        mean_pi_total=mean_total,
        mean_pi_co=mean_co,
        max_possible_mean_deficit=max_possible_mean_deficit,
        p5_deficit_threshold=float(p5_threshold),
        min_required_persistence_exposures=float(min(r['required_site_generations_95_zero_switch'] for r in power_rows)),
        max_required_persistence_exposures=float(max(r['required_site_generations_95_zero_switch'] for r in power_rows)),
    )
    json.dump(summary, open(os.path.join(OUT, "stage1_context_metrics.json"), "w"), indent=2)
    print(odf.to_string(index=False))
    print(adf.to_string(index=False))
    assert len(screened) == 192 and summary["benchmark_screened_below_cap"] == 192
    assert len(target_range) == 33 and summary["benchmark_target_range_below_cap"] == 33
    for nc in sorted(odf.Nc.unique()):
        sub = odf[odf.Nc == nc].set_index("mode")
        assert bool(sub.loc["within_site_persistent", "T_le_cap"]) is True
        assert bool(sub.loc["eventwise_orientation_average", "T_le_cap"]) is False
        assert bool(sub.loc["pooled_frequency", "T_le_cap"]) is False


if __name__ == "__main__":
    main()
