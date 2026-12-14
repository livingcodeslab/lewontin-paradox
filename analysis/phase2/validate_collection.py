#!/usr/bin/env python3
"""Validate a collected phase-2 assembly-class directory.

The expected direction inventory is read from the immutable per-pair
`.complete.json` records, so a valid run may contain fewer than two
files per pair when the source pair has only one completed direction.
"""
import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

MODELS = {"human_2comp", "short_only", "mean_only", "long_shift"}
PAIR_ROOT = Path("/moosefs/erikg/vgp/pri_alt/results/pairs")
BOOT = {
    "GC-conserving": {"sign_abs", "sign_B2", "sat_B2", "lin_B2"},
    "W/S": {"sign_abs", "sign_B2", "sat_B2", "lin_B2",
            "ws_sign_opposed", "ws_linear_opposed"},
}


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("directory", type=Path)
    ap.add_argument("ids", type=Path)
    ap.add_argument("--raw", action="store_true",
                    help="also verify the raw direction-file inventory")
    args = ap.parse_args()
    ids = args.ids.read_text().split()
    assert ids and len(set(ids)) == len(ids)
    pair_rows = read_tsv(Path(
        "results/vgp500/v1/swdef_audit/tract_opportunity_by_pair.tsv"))
    pair_to_species = {r["pair"]: r["species"] for r in pair_rows}
    assert all(pair in pair_to_species for pair in ids)
    n = len({pair_to_species[pair] for pair in ids})

    entries = read_tsv(args.directory / "phase2_entries.tsv")
    by_cat = defaultdict(set)
    by_cat_model = defaultdict(set)
    for row in entries:
        assert row["model"] in MODELS
        by_cat[row["cat"]].add(row["species"])
        by_cat_model[row["cat"], row["model"]].add(row["species"])
        assert math.isfinite(float(row["sign_meanAbs"]))
        assert math.isfinite(float(row["lin_meanB2"]))
    assert set(by_cat) == {"0.0", "1.0", "2.0"}, set(by_cat)
    for cat in by_cat:
        assert set(by_cat_model[cat, "human_2comp"]) == by_cat[cat]
    assert sum(len(v) for v in by_cat.values()) * len(MODELS) == len(entries)
    for cat in by_cat:
        for model in MODELS:
            assert by_cat_model[cat, model] == by_cat[cat]
    assert all(by_cat[c] <= {pair_to_species[p] for p in ids}
               for c in by_cat)
    observed_species = set().union(*by_cat.values())
    assert observed_species <= {pair_to_species[p] for p in ids}

    response = read_tsv(args.directory / "phase2_response_summary.tsv")
    assert len(response) == len(entries)
    retention = read_tsv(args.directory / "phase2_retention.tsv")
    assert len(retention) == n * 3 * 3

    for stem in ("sign", "sat", "linear"):
        rows = read_tsv(args.directory / f"phase2_{stem}_hist.tsv")
        sums = defaultdict(float)
        counts = defaultdict(int)
        seen = set()
        for row in rows:
            key = (row["species"], row["cat"], row["model"],
                   row["null"], row["response"])
            sums[key] += float(row["fraction"])
            counts[key] += int(row["n"])
            seen.add((row["species"], row["cat"], row["model"]))
        expected_groups = {(sp, cat, model)
                           for cat, species in by_cat.items()
                           for sp in species for model in MODELS}
        assert seen == expected_groups, (stem, len(seen),
                                         len(expected_groups))
        for key in sums:
            assert abs(sums[key] - 1.0) < 1e-9, (stem, key, sums[key])
            assert counts[key] >= 0

    boot = read_tsv(args.directory / "phase2_bootstrap.tsv")
    assert boot and all("pair" in r and "direction" in r for r in boot)
    boot_keys = [(r["pair"], r["direction"], r["cat"], r["metric"])
                 for r in boot]
    assert len(set(boot_keys)) == len(boot_keys), "duplicate bootstrap keys"
    got = Counter((r["cat"], r["metric"]) for r in boot)
    for cat, metrics in BOOT.items():
        for metric in metrics:
            assert got[cat, metric] > 0, (cat, metric, got[cat, metric])

    expected = set()
    for pair in ids:
        root = PAIR_ROOT / pair
        record = json.loads((root / ".complete.json").read_text())["per_direction"]
        for direction in record:
            paf = root / f"{pair}.{direction}.1to1.paf.gz"
            if paf.exists():
                expected.add(f"{pair}.{direction}")
    expected_pairs = {(pair, direction) for pair, direction in
                      (name.rsplit(".", 1) for name in expected)}
    def block_cats(pair, direction):
        path = args.directory / f"{pair}.{direction}.tsv"
        cats = set()
        with open(path, "rb") as handle:
            for line in handle:
                if not line.startswith((b"phase_block\t",
                                        b"phase_block_null\t")):
                    continue
                fields = line.split(b"\t", 6)
                if len(fields) > 4:
                    cats.add(fields[4].decode())
        return cats
    for cat, metrics in BOOT.items():
        wanted = {"GC-conserving": {"0", "1"}, "W/S": {"2"}}[cat]
        for metric in metrics:
            observed_pairs = {(r["pair"], r["direction"]) for r in boot
                              if r["cat"] == cat and r["metric"] == metric}
            assert observed_pairs <= expected_pairs, (
                cat, metric, sorted(observed_pairs - expected_pairs))
            for pair, direction in expected_pairs - observed_pairs:
                assert not (block_cats(pair, direction) & wanted), (
                    cat, metric, pair, direction, "no bootstrap row")

    raw_n = "not checked"
    if args.raw:
        observed = {p.stem for p in args.directory.glob("GCA_*.tsv")}
        assert observed == expected, (sorted(expected - observed),
                                      sorted(observed - expected))
        raw_n = len(observed)
    print(f"PASS | {len(ids)} pairs, {len(observed_species)}/{n} "
          f"unique-species entries, {len(entries)} model rows, "
          f"{len(response)} response rows, {len(boot)} bootstrap rows, "
          f"raw directions: {raw_n}")


if __name__ == "__main__":
    main()
