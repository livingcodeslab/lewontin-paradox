#!/usr/bin/env python3
"""Coarse orientation, GC-composition, benchmark-compatible aggregate context and testable plan."""
from __future__ import annotations
import os, json, hashlib
import numpy as np, pandas as pd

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

    # 3. Testable predictions with operational estimands, sampling/matching, uncertainty and thresholds
    preds = [
        dict(id="P1_orientation_persistence",
             prediction="A low total-diversity plateau from within-S copying bias requires persistent same-sign orientation/site preference; event-wise reverse-complement averaging collapses to W/S-only high-census diversity ~0.501 > 0.01643.",
             discriminating_observation="Within-class transmission excess across reciprocal reverse-complement orientations and multiple sites, with sign persistence across generations.",
             operational_estimand="Site-level within-class transmission excess b_site = (n_G - n_C)/n_total at informative G/C conversion or repair events, estimated separately in both reverse-complement orientations and across generations; secondary estimand is cross-orientation sign concordance of b_site.",
             sampling_matching_rule="Assay reciprocal reverse-complement constructs or matched strand orientations at >=10 independent sites with >=30 informative meioses/events per site, matched for mismatch type, GC context, transcription/DSB background and read depth; include both orientations and at least two genetic backgrounds.",
             uncertainty_procedure="Site-stratified exact binomial / beta-binomial hierarchical model with site and orientation random effects; 95% CI by site-block bootstrap; pre-specify family-wise coverage across the two orientations.",
             decision_threshold="Reject persistent within-class copying as a plateau mechanism if the one-sided 95% upper confidence bound on |b_site| is below the minimum baseline threshold 0.0131 in both orientations or if opposite orientations have opposite signs with |b_site| < 0.005 after orientation averaging; empirically compatible only if same-sign 95% lower bound exceeds 0.0131 and sign persists across generations.",
             current_evidence_status="Strand transfer asymmetry exists in yeast; direct persistent within-class b_GC/b_AT transmission is not established.",
             falsification_condition="If reverse-complement orientations are sampled symmetrically with a sign-flipping rule, the model predicts no low plateau; observing a low plateau with fully orientation-averaged copying would falsify this mechanism."),
        dict(id="P2_copying_vs_mutation_asymmetry",
             prediction="Asymmetric class mutation alone cannot generate the low plateau: matching baseline class frequency p*=.9989 requires eta~0.998 (W->S rate near double, S->W near zero) and still gives high-census T~0.5011 > cap; mutation can shift p but not suppress neutral within-class diversity.",
             discriminating_observation="Matched mutation-spectrum asymmetry estimates contrasted with segregation/conversion transmission bias, and conditional GC-conserving diversity vs copying opportunity.",
             operational_estimand="Contrast (i) class mutation asymmetry eta inferred from mutation-accumulation/trio substitution spectra with (ii) transmission bias b from segregation/conversion events; test whether residual GC-conserving diversity pi_co (or slope d log pi_co / d log Nc) covaries with copying opportunity after conditioning on class frequency p, mutation spectrum and mask/opportunity covariates.",
             sampling_matching_rule="Matched mutation-only null uses the same mutational spectrum and class frequency p as the copying model, with no within-class copying bias; empirical comparison samples climate/clade-matched species with matched core masks, recombination, GC and mutation-spectrum proxies, split into discovery and held-out species sets.",
             uncertainty_procedure="Block bootstrap by species and phylogenetic GLS with clade random effects; profile likelihood over eta, b and g; simultaneous 95% CIs across components and sensitivity to clade composition and mask definitions.",
             decision_threshold="Mutation-only model is rejected for a joint plateau explanation if no eta in [-1,1] jointly attains T<=0.01643, |beta|<=0.1 and observed GC at 95% confidence; copying-specific signal requires the 95% CI of the conditional copying-opportunity association with pi_co to exclude zero and magnitude at least the baseline within-class threshold g>=0.0131.",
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
             operational_estimand="Persistent within-class transmission excess |g| and shared sign-flip rate lambda estimated from longitudinal/resegregation or experimental evolution data; secondary threshold is persistence lifetime relative to 1/lambda_max and sign concordance across generations.",
             sampling_matching_rule="Longitudinal pedigrees or experimental populations with reciprocal orientations, >=3 generations/serial transfers, matched sites, and replication across at least two genetic backgrounds; sample >=20 informative events per site-generation and record sign changes.",
             uncertainty_procedure="Hierarchical Bayesian beta-binomial / Markov sign-switch model with site, orientation and generation effects; phylogenetic or block bootstrap for species-level series; posterior 95% intervals on |g| and lambda.",
             decision_threshold="Reject the baseline plateau mechanism if the 95% upper bound on persistent |g| is below 0.0131 for baseline parameters (or below 0.00785 across the full grid), or if the 95% lower bound on lambda exceeds the cap lambda_max(g) (range 1.94e-10-2.61e-8); compatibility requires lower 95% bound |g|>=0.0131 and upper 95% bound lambda<lambda_max(g).",
             current_evidence_status="Required magnitudes ~0.013-0.0135 at baseline are exploratory/unsupported by direct within-class transmission; thermodynamic and repair assays show identity effects but opposing components.",
             falsification_condition="If direct persistent within-class bias is bounded below the required g threshold or switching exceeds the cap across biologically relevant taxa, the copy-bias plateau mechanism is excluded."),
        dict(id="P5_gc_conserving_component",
             prediction="The plateau is a reduction of GC-conserving within-class diversity Q_S; W/S class heterozygosity alone is tiny (~0.0022), so models or observations that suppress only W/S heterozygosity cannot produce the observed total plateau.",
             discriminating_observation="Component-resolved GC-conserving diversity and census elasticity conditional on total diversity, class frequency, recombination/conversion opportunity, GC and mask against genealogy-conditioned neutral null.",
             operational_estimand="Component-specific pi_co and its census elasticity beta_co = d log pi_co / d log Nc conditional on total pi, class frequency p, recombination/conversion opportunity, GC and mask; test residual deficit relative to the genealogy-conditioned neutral null.",
             sampling_matching_rule="Use the 192 screened census-bearing species (and independent held-out clades) with matched core masks and sufficient local-neighbour/recombination coverage; compare total, W/S and GC-conserving components at matched census and opportunity bins; include linked-selection/demography competitor models.",
             uncertainty_procedure="Species-block and clade bootstrap; phylogenetic GLS/PGLS with measurement-error covariances; simultaneous 95% confidence bands over Nc and sensitivity to mask and pair construction; pre-register primary species set.",
             decision_threshold="Support an empirical GC-conserving suppression signal only if the 95% CI of the conditional pi_co deficit excludes zero and its absolute reduction is at least 0.01 (the model plateau requires an order-of-magnitude reduction from neutral saturation); fail to find a deficit if the 95% CI includes 0, and reject copying-bias attribution if the deficit is fully explained by the matched linked-selection/demographic null.",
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
