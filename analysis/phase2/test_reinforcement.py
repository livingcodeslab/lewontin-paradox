#!/usr/bin/env python3
"""Synthetic checks for the reinforcement statistic and block weights."""
import numpy as np
from reinforcement import reinforcement_contrasts
from reinforcement_bootstrap import block_ratio, bootstrap_direction


def w_oriented_sign(focal_q, focal_t, neighbor_q, neighbor_t):
    """Sign of a neighboring GC allele on the focal W-bearing homolog."""
    at = {"A", "T"}
    gc = {"G", "C"}
    assert {focal_q, focal_t} in ({"A", "G"}, {"A", "C"},
                                  {"T", "G"}, {"T", "C"})
    if {neighbor_q, neighbor_t} in ({"A", "G"}, {"A", "C"},
                                    {"T", "G"}, {"T", "C"}):
        w_on_query = focal_q in at
        gc_on_query = neighbor_q in gc
        return 1 if gc_on_query == w_on_query else -1
    return 0


def main():
    # An isolated W/S site has no surrounding GC contrast.
    assert reinforcement_contrasts(-1.0, -1.0) == (0.0, 0.0, 0.0)
    # Negative W-oriented neighbors lie on the S-bearing homolog and
    # reinforce its GC advantage.
    ro, rn, delta = reinforcement_contrasts(-1.4, -1.2)
    assert np.isclose(ro, .4) and np.isclose(rn, .2) and np.isclose(delta, .2)
    # Positive W-oriented neighbors oppose that advantage.
    ro, rn, delta = reinforcement_contrasts(-.6, -1.2)
    assert np.isclose(ro, -.4) and np.isclose(rn, .2) and np.isclose(delta, -.6)

    # Homolog exchange leaves the W-oriented contribution of every
    # neighboring W/S allele unchanged.
    rng = np.random.default_rng(42)
    bases = np.array(list("ACGT"))
    ws_pairs = [("A", "G"), ("G", "A"), ("A", "C"), ("C", "A"),
                ("T", "G"), ("G", "T"), ("T", "C"), ("C", "T")]
    for _ in range(1000):
        fq, ft = ws_pairs[rng.integers(len(ws_pairs))]
        nq, nt = rng.choice(bases, size=2, replace=True)
        before = w_oriented_sign(fq, ft, nq, nt)
        after = w_oriented_sign(ft, fq, nt, nq)
        assert before == after, ((fq, ft, nq, nt), before, after)

    # Block contributions are weighted by callable W/S count, not by an
    # unweighted mean of block-specific ratios.
    n = [1, 3]
    d = [.2, .4]
    assert np.isclose(block_ratio(n, d, [0, 1]), .15)
    assert np.isclose(block_ratio(n, d, [0, 0]), .2)
    assert np.isclose(block_ratio(n, d, [1, 1]), .4 / 3)

    # End-to-end raw-block extraction: the S-bearing homolog has one
    # extra GC allele in the first block and three in the second, so the
    # count-weighted contrast is (1*1 + 3*1) / (1 + 3) = 1.
    from pathlib import Path
    from tempfile import TemporaryDirectory
    fields = ["0"] * 32
    def row(kind, block, start, all_value, complete_value,
            n_all, n_complete):
        f = fields.copy()
        f[0] = kind
        f[1] = block
        f[2] = str(start)
        f[3] = str(start + 5_000_000)
        f[4] = "2"
        f[5] = "human_2comp"
        f[19] = str(n_all)
        f[20] = str(all_value)
        f[24] = str(n_complete)
        f[25] = str(complete_value)
        return "\t".join(f)
    with TemporaryDirectory() as td:
        path = Path(td) / "toy.tsv"
        path.write_text("\n".join([
            row("phase_block", "chr1", 0, -1, -1, 1, 1),
            row("phase_block_null", "chr1", 0, 0, 0, 1, 1),
            row("phase_block", "chr2", 0, -1, -1, 3, 1),
            row("phase_block_null", "chr2", 0, 2, 0, 3, 1),
        ]) + "\n")
        result = bootstrap_direction(
            path, 10, np.random.default_rng(17))
        human = {(r["model"], r["eligibility"]): r for r in result}
        assert human["human_2comp", "all"]["delta"] == 1
        assert human["human_2comp", "complete"]["delta"] == 1
        assert human["human_2comp", "all"]["interval_sign"] == 1
    print("PASS | isolated W/S, reinforcing/opposing neighbors, "
          "homolog exchange, unequal block weights and raw-block pairing")


if __name__ == "__main__":
    main()
