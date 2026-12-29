#!/usr/bin/env python3
"""Coarse orientation, GC-composition and aggregate-observation sanity checks."""
from __future__ import annotations
import os, json, hashlib
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = HERE
TARGET = 0.01643


def main():
    # 1. Orientation persistence versus event-wise cancellation (existing Stage 5 audited table)
    ori = pd.read_csv(os.path.join(REPO, "analysis", "molecular_origins_stage5",
                                   "stage5_orientation.tsv"), sep="\t")
    # nearest rows to 1e8 and 1e13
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

    # 2. Aggregate observed diversity summaries (not a fit; sanity context only)
    sources = [
        ("results/vgp500/v1/analysis_dataset_primary.tsv", "analysis_dataset_primary"),
        ("results/vgp500/v1/analysis_dataset.tsv", "analysis_dataset_all"),
    ]
    arows = []
    for rel, label in sources:
        path = os.path.join(REPO, rel)
        d = pd.read_csv(path, sep="\t")
        v = pd.to_numeric(d["pi_total"], errors="coerce").dropna()
        sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
        arows.append(dict(dataset=label, source_path=rel, source_sha256=sha,
                          n_rows=int(len(d)), n_pi_total=int(len(v)),
                          pi_total_min=float(v.min()), pi_total_median=float(v.median()),
                          pi_total_max=float(v.max()),
                          fraction_le_cap=float((v <= TARGET).mean()),
                          definition="observed total nucleotide diversity in VGP window analysis; masks and pair construction unchanged; not fitted to model"))
    adf = pd.DataFrame(arows)
    adf.to_csv(os.path.join(OUT, "stage1_aggregate_observations.tsv"), sep="\t",
               index=False, float_format="%.12g")

    # 3. Testable predictions and decisive comparisons (analysis plan)
    preds = [
        dict(id="P1_orientation_persistence",
             prediction="A low total-diversity plateau from within-S copying bias requires persistent same-sign orientation/site preference; event-wise reverse-complement averaging collapses to W/S-only high-census diversity ~0.501 > 0.01643.",
             discriminating_observation="Measure strand- and orientation-specific within-class transmission in the same germline assay across both orientations and multiple sites; test persistence across generations and backgrounds.",
             current_evidence_status="Strand transfer asymmetry exists in yeast; direct persistent within-class b_GC/b_AT transmission is not established.",
             falsification_condition="If reverse-complement orientations are sampled symmetrically with sign-flipping rule, the model predicts no low plateau; observing a low plateau with fully orientation-averaged copying would falsify this mechanism."),
        dict(id="P2_copying_vs_mutation_asymmetry",
             prediction="Asymmetric class mutation alone cannot generate the low plateau: matching baseline class frequency p*=.9989 requires eta~0.998 and still gives high-census T~0.5011 > cap; mutation can shift p but not suppress neutral within-class diversity.",
             discriminating_observation="Contrast mutation-spectrum asymmetry (germline trios/mutation accumulation) with transmission distortion; test whether GC-conserving diversity is suppressed independently of class allele frequency.",
             current_evidence_status="Mutation spectra are strand/context asymmetric, but direct persistent copying preference is separate and unmeasured.",
             falsification_condition="A mutation-only stationary model with admissible rates that simultaneously gives T<=0.01643, |beta|<=0.1, and observed GC composition would falsify the claimed distinction."),
        dict(id="P3_gc_composition_joint_constraint",
             prediction="With symmetric mutation and positive S-over-W bias delta>0, stationary class frequency exceeds 1/2; at calibrated delta=.178, U=7.87e-6, mu=4.61e-9 across defensible ranges p*>0.993, incompatible with observed vertebrate GC 0.386-0.457 below 1/2. Holding p at observed GC requires eta<-1 (negative S->W mutation).",
             discriminating_observation="Jointly predict genome-wide GC content, its distribution across clades/recombination environments, and W/S diversity; test whether bias is focal/transient/opposed by W-biased mutation or conversion.",
             current_evidence_status="Aggregate GC range 0.386-0.457 is from manuscript/charter; minimal bare model predicts near-fixation of S at genome-wide equilibrium.",
             falsification_condition="If a genome-wide equilibrium model with admissible positive mutation rates and the stated parameter ranges jointly fits GC content and the plateau, this composition objection is resolved."),
        dict(id="P4_within_class_parameter_threshold",
             prediction="At calibrated parameters the static high-census cap requires within-S persistence magnitude g above a threshold (~0.0078-0.208 across parameter grid; baseline ~0.014-0.05) and switching lambda below a finite cap (~1.9e-10-2.6e-8 depending on g/parameters).",
             discriminating_observation="Direct measurements or perturbation assays of within-class conversion bias and sign-flip/persistence rate; compare matched static, half-root, full-root and orientation-averaged models.",
             current_evidence_status="Required magnitudes ~0.013-0.0135 at baseline are exploratory/unsupported by direct within-class transmission; thermodynamic and repair assays show identity effects but opposing components.",
             falsification_condition="If direct persistent within-class bias is bounded far below the required g threshold or switching exceeds the cap across biologically relevant taxa, the copy-bias plateau mechanism is excluded."),
        dict(id="P5_gc_conserving_component",
             prediction="The plateau is a reduction of GC-conserving within-class diversity Q_S; W/S class heterozygosity alone is tiny (~0.0022), so models or observations that suppress only W/S heterozygosity cannot produce the observed total plateau.",
             discriminating_observation="Component-resolved diversity (W/S versus GC-conserving) across census size, conditioning on total diversity and mask/opportunity; compare with linked-selection/demography alternatives.",
             current_evidence_status="Prior dialectic found persistent conditional GC-conserving undercoverage; this is an empirical test target, not established as copying.",
             falsification_condition="If total diversity is reduced while GC-conserving identity diversity remains at neutral high-census saturation, within-class copying bias cannot be the explanation."),
    ]
    pd.DataFrame(preds).to_csv(os.path.join(OUT, "stage1_testable_predictions.tsv"),
                               sep="\t", index=False)
    summary = dict(
        orientation_rows=len(odf), aggregate_rows=len(adf), predictions=len(preds),
        orientation_modes=odf["mode"].unique().tolist(),
    )
    json.dump(summary, open(os.path.join(OUT, "stage1_context_metrics.json"), "w"), indent=2)
    print(odf.to_string(index=False))
    print(adf.to_string(index=False))
    # assertions
    for nc in sorted(odf.Nc.unique()):
        sub = odf[odf.Nc == nc].set_index("mode")
        assert bool(sub.loc["within_site_persistent", "T_le_cap"]) is True
        assert bool(sub.loc["eventwise_orientation_average", "T_le_cap"]) is False
        assert bool(sub.loc["pooled_frequency", "T_le_cap"]) is False


if __name__ == "__main__":
    main()
