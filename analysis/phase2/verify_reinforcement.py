#!/usr/bin/env python3
"""Independent regression checks for the reported reinforcement values."""
from pathlib import Path
import pandas as pd

ROOT = Path("results/vgp500/v1/phase2_pilot")
EXPECTED = {
    "hap125": (125, 112, 113, 107, 0.008835516280937039,
               0.004587392117220812),
    "pseudo": (301, 279, 261, 270, 0.011754788555428108,
               0.005510626642241334),
    "other": (91, 82, 80, 81, 0.009722109347792163,
              0.004591146954630476),
}


def main():
    for label, (n, positive_all, positive_complete, positive_models,
                median_all, median_complete) in EXPECTED.items():
        entries = pd.read_csv(ROOT / label / "phase2_entries.tsv", sep="\t")
        entries = entries[entries.cat == 2].copy()
        entries["delta_all"] = (entries.null_lin_meanB -
                               entries.lin_meanB)
        entries["delta_complete"] = (
            entries.null_lin_complete_meanB -
            entries.lin_complete_meanB)
        human = entries[entries.model == "human_2comp"]
        assert len(human) == n
        assert int((human.delta_all > 0).sum()) == positive_all
        assert int((human.delta_complete > 0).sum()) == positive_complete
        assert abs(human.delta_all.median() - median_all) < 1e-12
        assert abs(human.delta_complete.median() - median_complete) < 1e-12
        wide = entries.pivot(index="species", columns="model",
                             values="delta_all")
        assert int((wide > 0).all(axis=1).sum()) == positive_models
    boot = pd.read_csv(
        ROOT / "reinforcement/reinforcement_bootstrap_directions.tsv",
        sep="\t")
    assert (boot.replicates == 1000).all()
    expected_concordant = {
        "hap125": (106, 101), "pseudo": (266, 255), "other": (86, 79)}
    summary = pd.read_csv(
        ROOT / "reinforcement/reinforcement_bootstrap_summary.tsv", sep="\t")
    for label, (pairs, positive) in expected_concordant.items():
        row = summary[(summary.assembly_class == label) &
                      (summary.model == "human_2comp") &
                      (summary.eligibility == "all")].iloc[0]
        assert row.direction_concordant_pairs == pairs
        assert row.concordant_positive == positive
    print("PASS | reinforcement counts, paired medians, model consistency "
          "and 1,000-replicate direction intervals")


if __name__ == "__main__":
    main()
