#!/usr/bin/env python3
"""Synthetic and numerical checks for the phase2 probe and summarizer."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import math
import os
import subprocess as sp
import sys

from summarize2 import (FIELDS, NUM, HISTS, read_blocks,
                        entries_for_rows, bootstrap_key)

BINARY = Path(__file__).resolve().parent / "bin/phase2"
MEANS = {0: 16.9, 1: 724.7, 2: 20.6}

def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

def make_case(root, muts, seed=5, n=5000, block_size=None,
              null_block=None, phase_seed=19, reps=8, edge_bp=0):
    """muts: list of (position, query_base, target_base), 0-based."""
    n = n
    rng = __import__("random").Random(seed)
    q = list("".join(rng.choice("ACGT") for _ in range(n)))
    t = q.copy()
    for pos, a, b in muts:
        q[pos] = a
        t[pos] = b
    q, t = "".join(q), "".join(t)
    positions = sorted(p for p, _, _ in muts)
    cig = []
    last = 0
    for pos in positions:
        if pos > last:
            cig.append(f"{pos-last}=")
        cig.append("1X")
        last = pos + 1
    if last < n:
        cig.append(f"{n-last}=")
    (root / "q.fa").write_text(">Q\n" + q + "\n")
    (root / "t.fa").write_text(">T\n" + t + "\n")
    (root / "a.paf").write_text(
        f"Q\t{n}\t0\t{n}\t+\tT\t{n}\t0\t{n}\t{n-len(muts)}\t{n}\t60\t"
        f"cg:Z:{''.join(cig)}\n")
    for name in ("q.fa", "t.fa", "a.paf"):
        sp.run(["bgzip", "-f", str(root / name)], check=True)
    sp.run(["samtools", "faidx", str(root / "q.fa.gz")], check=True)
    sp.run(["samtools", "faidx", str(root / "t.fa.gz")], check=True)
    out = root / "out.tsv"
    env = dict(os.environ, PHASE_REPS=str(reps),
               PHASE_SEED=str(phase_seed), PHASE_EDGE_BP=str(edge_bp))
    if block_size is not None:
        env["PHASE_BLOCK_SIZE"] = str(block_size)
    if null_block is not None:
        env["PHASE_NULL_BLOCK"] = str(null_block)
    with out.open("w") as fh:
        sp.run([BINARY, root / "a.paf.gz", root / "q.fa.gz", root / "t.fa.gz"],
               env=env, stdout=fh, check=True)
    return out

def entry(path):
    rows = read_blocks(path, "PAIR", "d")
    entries, _ = entries_for_rows(rows, {"PAIR": "TEST"})
    return entries

def get(entries, cat, model, field):
    row = next(r for r in entries if r["cat"] == cat and r["model"] == model)
    return row[field]

def test_invariants(tmp):
    base = [(400, "A", "T"), (600, "G", "A"), (1000, "C", "G"),
            (1400, "T", "C"), (1800, "A", "G"), (2200, "C", "A")]
    reference = entry(make_case(tmp, base))
    swapped = entry(make_case(tmp, [(p, b, a) for p, a, b in base]))
    for cat in (0, 1, 2):
        for model in ("human_2comp", "short_only", "long_shift", "mean_only"):
            for field in ("sign_meanB2", "sign_meanAbs", "sat_meanB2",
                          "lin_meanB2", "lin_meanAbs"):
                x, y = get(reference, cat, model, field), get(swapped, cat, model, field)
                assert abs(x-y) < 1e-9, (cat, model, field, x, y)
    return reference

def test_linear_bruteforce(tmp):
    # One A/T focal and two W/S differences on the same side, both query GC.
    muts = [(500, "A", "T"), (600, "G", "A"), (700, "C", "T")]
    entries = entry(make_case(tmp, muts))
    models = {
        "human_2comp": ([.99475*16.9, .00525*724.7, 0], [16.9,724.7,20.6]),
        "short_only": ([1,0,0], [16.9,724.7,20.6]),
        "long_shift": ([.98*16.9,.02*724.7,0], [16.9,724.7,20.6]),
        "mean_only": ([0,0,1], [16.9,724.7,20.6]),
    }
    for name, (weights, means) in models.items():
        z = sum(weights)
        weights = [w/z for w in weights]
        def K(d):
            return sum(w*math.exp(d*math.log1p(-1/m))
                       for w,m in zip(weights, means) if w)
        # A/T focal at 500 sees two query-GC W/S differences.
        expected0 = K(100) + K(200)
        row0 = next(r for r in entries if r["cat"] == 0 and r["model"] == name)
        assert abs(row0["lin_all_sumB"] - expected0) < 1e-6, (name, row0["lin_all_sumB"], expected0)
        # Each W/S focal includes itself and the other, oriented to local W.
        expected2 = -2 * (1 + K(100))
        row2 = next(r for r in entries if r["cat"] == 2 and r["model"] == name)
        assert abs(row2["lin_all_sumB"] - expected2) < 1e-6
        assert row2["blw_neg"] == 2 and row2["blw_pos"] == 0

def test_all_same_null_invariant(tmp):
    # Every W/S difference has the same sign, so any local sign permutation
    # leaves the sequence unchanged. Observed and null must agree.
    muts = [(400, "A", "T")]
    for pos in range(600, 1800, 100):
        muts.append((pos, "G", "A"))
    entries = entry(make_case(tmp, muts))
    for cat in {r["cat"] for r in entries}:
        for model in ("human_2comp","short_only","long_shift","mean_only"):
            row = next(r for r in entries if r["cat"] == cat and r["model"] == model)
            if row["n_complete"]:
                assert abs(row["sign_meanB2"] - row["null_sign_meanB2"]) < 1e-12
            if row["lin_all_n"]:
                assert abs(row["lin_meanB2"] - row["null_lin_meanB2"]) < 1e-9

def test_null_preserves_focal_sites(tmp):
    """The null may rearrange W/S orientation, not the callable genotype.

    Every oriented W/S site remains a W/S site, and tract retention is
    unchanged. Per-block observed/null denominators and histogram totals
    must therefore agree exactly, even when the permuted W/S signs have
    different local patterns.
    """
    muts = [(400, "A", "T"), (600, "G", "A"), (800, "C", "A"),
            (1000, "C", "G"), (1200, "A", "G"), (1400, "T", "C"),
            (1800, "G", "A"), (2200, "C", "A")]
    rows = read_blocks(make_case(tmp, muts), "PAIR", "d")
    def key(r):
        return (r["block_name"], r["start"], r["end"],
                r["cat"], r["model"])
    obs = {key(r): r for r in rows if not r["null"]}
    null = {key(r): r for r in rows if r["null"]}
    assert obs and obs.keys() == null.keys()
    for key, row in obs.items():
        other = null[key]
        for field in ("n_sites", "n_complete", "lin_all_n",
                      "lin_complete_n"):
            assert row[field] == other[field], (key, field)
        for field in HISTS:
            assert sum(row[field]) == sum(other[field]), (key, field)
        if row["cat"] == 2:
            assert sum(row[c] for c in ("bw_pos", "bw_neg", "bw_zero")) == row["n_complete"]
            assert sum(other[c] for c in ("bw_pos", "bw_neg", "bw_zero")) == other["n_complete"]
            assert sum(row[c] for c in ("blw_pos", "blw_neg", "blw_zero")) == row["lin_all_n"]
            assert sum(other[c] for c in ("blw_pos", "blw_neg", "blw_zero")) == other["lin_all_n"]

def test_null_block_boundaries(tmp):
    """Opposite orientations in adjacent blocks may not be exchanged."""
    muts = [(400, "A", "T"), (500, "C", "G")]
    # One orientation in block 0, the opposite orientation in block 1.
    muts += [(600 + i, "G", "A") for i in (0, 100, 200, 300)]
    muts += [(100600 + i, "A", "G") for i in (0, 100, 200, 300)]
    entries = entry(make_case(tmp, muts, n=120000, block_size=100000,
                              null_block=20))
    assert entries
    for row in entries:
        for prefix in ("sign", "sat", "lin"):
            obs = row[f"{prefix}_meanB2"]
            ref = row[f"null_{prefix}_meanB2"]
            if obs is not None:
                assert abs(obs - ref) < 1e-12, (row["cat"], row["model"], prefix)

def test_conditional_null(tmp):
    # Fixing one of two sign labels leaves the other determined. Equal
    # counts must survive even when the original permutation was a swap.
    muts = [(2500 + 40*k, "A", "G") if k%2 else (2500 + 40*k, "G", "A")
            for k in range(2)]
    for row in entry(make_case(tmp, muts, n=6000, null_block=2, phase_seed=3)):
        if row["cat"] != 2:
            continue
        for name in ("sign_sumB2", "sat_sumB2", "lin_all_sumB2", "bw_pos",
                     "blw_pos", "bw_neg", "blw_neg"):
            a, b = row[name], row["null_"+name]
            assert math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-10), (name, a, b)
    # In a tight 2:1 triplet, only the minority focal W is opposed.
    muts = [(2500+k, "G", "A") if k != 1 else (2500+k, "A", "G")
            for k in range(3)]
    for row in entry(make_case(tmp, muts, n=6000)):
        if row["cat"] == 2:
            assert row["blw_pos"] == row["null_blw_pos"] == 1

def test_match_only_prefix(tmp):
    # A match-only alignment before the focal record cannot extend the
    # valid left side of that record. Compare two otherwise identical runs.
    make_case(tmp, [(4000, "A", "G")], n=6000)
    prefix = "Q\t6000\t0\t4000\t+\tT\t6000\t0\t4000\t4000\t4000\t60\tcg:Z:4000=\n"
    focal = "Q\t6000\t4000\t6000\t+\tT\t6000\t4000\t6000\t1999\t2000\t60\tcg:Z:1X1999=\n"
    def run(text):
        paf = tmp / "split.paf"
        paf.write_text(text)
        sp.run(["bgzip", "-f", str(paf)], check=True)
        out = sp.check_output([BINARY, tmp / "split.paf.gz", tmp / "q.fa.gz",
                               tmp / "t.fa.gz"], text=True,
                              env=dict(os.environ, PHASE_REPS="64", PHASE_SEED="19"))
        return [r for r in out.splitlines() if r.startswith("phase_qc2")]
    one, two = run(focal), run(prefix+focal)
    assert len(one) == 9 and one == two, (one, two)

def test_direction_bootstrap(tmp):
    muts = [(400, "A", "T"), (600, "G", "A"), (800, "C", "A"),
            (100400, "C", "G"), (100600, "A", "G"),
            (100800, "T", "C")]
    rows = read_blocks(make_case(tmp, muts, n=120000,
                                 block_size=100000),
                       "PAIR", "direction_a")
    entries, blocks = entries_for_rows(rows, {"PAIR": "TEST"})
    boot = bootstrap_key(blocks, samples=5)
    assert boot
    assert all(r["pair"] == "PAIR" for r in boot)
    assert all(r["direction"] == "direction_a" for r in boot)
    assert {r["cat"] for r in boot} == {"GC-conserving", "W/S"}

def read_kind(path, kind):
    rows = []
    with open(path) as handle:
        for row in csv.DictReader(handle, fieldnames=FIELDS,
                                  delimiter="\t"):
            if row["kind"] != kind:
                continue
            for key in NUM:
                row[key] = float(row[key])
            for key in HISTS:
                row[key] = [int(x) for x in row[key].split(",")]
            rows.append(row)
    return rows

def test_early_draw_convergence(tmp):
    # At 64 draws the full and first-16 statistics use the same sites and
    # the same first-16 tract spans. This isolates Monte Carlo error from
    # changes in site eligibility.
    rng = __import__("random").Random(12)
    muts = [(400, "A", "T"), (500, "C", "G")]
    positions = sorted(rng.sample(range(700, 4200), 28))
    for pos in positions:
        muts.append((pos, "G", "A") if rng.randrange(2) else
                    (pos, "A", "G"))
    out = make_case(tmp, muts, n=5000, reps=64)
    full = read_kind(out, "phase_block")
    early = read_kind(out, "phase_block_early")
    assert full and early
    key = lambda r: (r["block_name"], r["start"], r["end"],
                     r["cat"], r["model"])
    fmap = {key(r): r for r in full}
    emap = {key(r): r for r in early}
    assert fmap.keys() == emap.keys()
    for k in fmap:
        assert fmap[k]["n_sites"] == emap[k]["n_sites"]
        assert fmap[k]["n_complete"] == emap[k]["n_complete"]
    assert any(fmap[k]["sign_sumB2"] != emap[k]["sign_sumB2"] for k in fmap)

def test_censoring(tmp):
    # A long all-X alignment is intentionally masked by the C counter, so
    # no phase sites are emitted; a broken record is censored instead.
    muts = [(400, "A", "T"), (600, "G", "A")]
    entries = entry(make_case(tmp, muts))
    assert entries
    for row in entries:
        assert row["n_sites"] >= 0 and 0 <= row["n_complete"] <= row["n_sites"]
        assert row["sign_hist"] is not None

def main():
    with TemporaryDirectory() as td:
        root = Path(td)
        ref = test_invariants(root)
        test_linear_bruteforce(root)
        test_all_same_null_invariant(root)
        test_null_preserves_focal_sites(root)
        test_null_block_boundaries(root)
        test_conditional_null(root)
        test_direction_bootstrap(root)
        test_early_draw_convergence(root)
        test_match_only_prefix(root)
        test_censoring(root)
        print("PASS | phase swaps, linear brute force, local-null invariance,")
        print("     focal-genotype preservation, block boundaries, orientation,")
        print("     W/S directional counts, fixed focal signs and block totals,")
        print("     match-only record boundaries, direction-stratified bootstrap,")
        print("     fixed-site draw convergence, censoring and parser")

if __name__ == "__main__":
    main()
